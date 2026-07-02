import logging

import pytest
from _pytest.logging import caplog as _caplog  # noqa: F401
from loguru import logger


@pytest.fixture
def caplog(_caplog):  # noqa: F811
    class PropogateHandler(logging.Handler):
        def emit(self, record) -> None:
            logging.getLogger(record.name).handle(record)

    logger.add(PropogateHandler(), format='{message}')
    yield _caplog
