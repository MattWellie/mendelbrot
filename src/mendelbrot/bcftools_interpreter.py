"""
This is a collection of methods to attempt the parsing of BCFTools CSQ
format protein consequence strings into HGVS p. notation

BCFTools outputs c.nnnnnn DNA positions, and long form single-letter AA protein changes
The DNA entries are not as simple to translate from chromosomal to transcript locations

The HGVS python package was supposed to be able to do all this, but it's rubbish
"""

import re

from loguru import logger

IUPAC_LOOKUP = {
    'A': 'Ala',
    'C': 'Cys',
    'D': 'Asp',
    'E': 'Glu',
    'F': 'Phe',
    'G': 'Gly',
    'H': 'His',
    'I': 'Ile',
    'K': 'Lys',
    'L': 'Leu',
    'M': 'Met',
    'N': 'Asn',
    'P': 'Pro',
    'Q': 'Gln',
    'R': 'Arg',
    'S': 'Ser',
    'T': 'Thr',
    'V': 'Val',
    'W': 'Trp',
    'Y': 'Tyr',
    '*': 'Ter',
}

FRAMESHIFT_RE_1 = re.compile(r'^(?P<codon1>\d+)(?P<ref>[A-Z.*]+)>(?P<codon2>\d+)(?P<alt>[A-Z.*]+)$')
FRAMESHIFT_RE_2 = re.compile(r'^(?P<codon1>\d+)(?P<ref>[\w.*]+)>(?P<codon2>\d+)(?P<alt>[\w.*]+)$')
MISSENSE_RE = re.compile(r'^(?P<codon1>\d+)(?P<ref>\w)>(?P<codon2>\d+)(?P<alt>\w)$')
STOP_GAIN_RE_1 = re.compile(r'^(?P<codon1>\d+)(?P<ref>\w+)>(?P<codon2>\d+)(?P<alt>[\w*]+)$')
STOP_GAIN_RE_2 = re.compile(
    r'^(?P<codon1>\d+)(?P<ref>[\w.]+?)(?P<term1>\d+)>(?P<codon2>\d+)(?P<ref2>[\w.]+?)(?P<term2>\d+)$',
)
STOP_GAIN_RE_3 = re.compile(r'^(?P<codon1>\d+)(?P<ref>[\w.]+?)(?P<term1>\d+)>(?P<codon2>\d+)(?P<ref2>[\w.*]+?)$')
INT_END_RE = re.compile(r'..(?P<term>\d+)$')
INFRAME_INS_RE = re.compile(r'^(?P<codon1>\d+)(?P<ref>\w)>(?P<codon2>\d+)(?P<alt>[\w]+)$')
TYPES_RE = re.compile('frameshift|missense|stop_gained|synonymous|inframe_insertion')


def process_missense(alteration: str) -> str:
    """We expect a missense, so look for a missense."""
    missense_groups = MISSENSE_RE.search(alteration)
    if not missense_groups:
        logger.warning(f'No missense found in {alteration}')
        return alteration

    return f'p.{IUPAC_LOOKUP[missense_groups["ref"]]}{missense_groups["codon1"]}{IUPAC_LOOKUP[missense_groups["alt"]]}'


def process_frameshift(alteration: str) -> str:
    """Tougher one, arbitrary length, may be condensed..."""
    fs_groups = FRAMESHIFT_RE_1.search(alteration)
    if not fs_groups:
        fs_groups = FRAMESHIFT_RE_2.search(alteration)
        if not fs_groups:
            logger.warning(f'No frameshift found in {alteration}')
            return alteration

    codon = int(fs_groups['codon1'])
    ref = fs_groups['ref']
    alt = fs_groups['alt']

    # HGVS nomenclature should start with the first altered base
    codon_bump = False
    # allow for case where both ref and alt are termination codons? Iffy about this
    # other iffy cases remain, e.g. "882A*>882A" and "38*>38*"
    if (ref[0] == alt[0]) and ref[0] != '*':
        codon += 1
        codon_bump = True

    # find a terminating change
    try:
        first_ref = IUPAC_LOOKUP[ref[1 if codon_bump else 0]]
        first_alt = IUPAC_LOOKUP[alt[1 if codon_bump else 0]]
    except (IndexError, KeyError):
        logger.error(f'Failed IUPAC lookup, ref={ref}, alt={alt}. Alteration={alteration}, type=Frameshift')
        return alteration

    if alt.endswith('*'):
        fs_length = len(alt) - 1 if codon_bump else len(alt)
        return f'p.{first_ref}{codon}{first_alt}fs*{fs_length}'

    # e.g. 834PYVMVRERESFLAPSSGVQP..941>834PVRHGEGKRELPCPQLRCAA..859
    if match := re.search(INT_END_RE, alt):
        end = int(match.group('term'))
        difference = end - codon
        return f'p.{first_ref}{codon}{first_alt}fs*{difference}'

    return alteration


def process_stop_gained(alteration: str) -> str:
    """Example: 128W>128*"""

    try:
        if sg_groups := STOP_GAIN_RE_1.search(alteration):
            return f'p.{IUPAC_LOOKUP[sg_groups["ref"][0]]}{sg_groups["codon1"]}Ter'

        if sg_groups := STOP_GAIN_RE_2.search(alteration):
            return f'p.{IUPAC_LOOKUP[sg_groups["ref"][0]]}{sg_groups["codon1"]}Ter{sg_groups["term2"]}'

        if sg_groups := STOP_GAIN_RE_3.search(alteration):
            ref0 = IUPAC_LOOKUP[sg_groups['ref'][0]]
            ref2 = IUPAC_LOOKUP[sg_groups['ref2'][0]]
            return f'p.{ref0}{sg_groups["codon1"]}{ref0}{ref2}fs*{len(sg_groups["ref2"])}'
    except KeyError:
        logger.error(f'Failed IUPAC lookup in alteration={alteration}, type=Stop_gained')
        return alteration

    logger.warning(f'No stop gained found in {alteration}')
    return alteration

def process_inframe_insertion(alteration: str) -> str:
    """
    We expect an inframe_insertion, so look for an inframe_insertion. e.g. "1677D>1677DQGD".
    https://hgvs-nomenclature.org/stable/recommendations/protein/insertion
    bcftools' output doesn't contain enough context to generate fully HGVS compliant notation here -
    - the notation should say "p.nA_n+1AinsAAA", including the WT next AA, then the inserted sequence
    - bcftools' annotation stops at the current AA, then includes the inserted sequence
    This returns a formatted results, but is not formally HGVS compliant
    """

    if ii_groups := INFRAME_INS_RE.search(alteration):
        return f'p.{IUPAC_LOOKUP[ii_groups["ref"]]}{ii_groups["codon1"]}ins{"".join([IUPAC_LOOKUP[aa] for aa in ii_groups["alt"][1:]])}'
    logger.warning(f'No inframe insertion found in {alteration}')
    return alteration

def classify_change(alteration: str, consequence: str | None = None) -> str:
    """Detect some known variant types."""
    # trust correctly assigned consequences
    if alteration.startswith('p.'):
        logger.debug(f'Detected {alteration} as a p., no processing')
        return alteration

    if consequence:
        match consequence:
            case 'missense':
                return process_missense(alteration)
            case 'frameshift':
                return process_frameshift(alteration)
            case 'stop_gained':
                return process_stop_gained(alteration)
            case 'inframe_insertion':
                return process_inframe_insertion(alteration)
            case 'synonymous':
                return 'p.='

    return alteration
