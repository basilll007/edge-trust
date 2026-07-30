"""Logging configuration shared by every pipeline script.

Every script must call :func:`setup_logger` once at start-up so that a
timestamped log file and console output are both produced, and must call
:func:`log_run_footer` (or emit an equivalent summary) before exiting.
"""

from __future__ import annotations

import logging
import platform
import sys
import time
from pathlib import Path

try:
    import psutil
except ImportError:  # pragma: no cover - psutil is optional
    psutil = None


def setup_logger(name: str, log_dir: str | Path = "logs") -> logging.Logger:
    """Create a logger that writes to both stdout and a timestamped file.

    Parameters
    ----------
    name:
        Logger / script name, used to name the log file.
    log_dir:
        Directory in which to write the log file (created if missing).
    """
    log_dir = Path(log_dir)
    log_dir.mkdir(parents=True, exist_ok=True)
    timestamp = time.strftime("%Y%m%dT%H%M%S")
    log_path = log_dir / f"{timestamp}_{name}.log"

    # Handlers are attached to the ROOT logger (not just the script's named
    # logger) so that module-level loggers used throughout src/trustworthy_grn
    # (each created via logging.getLogger(__name__), e.g. "trustworthy_grn.grn")
    # propagate up and are captured in the same file + console output, rather
    # than being silently dropped because only a sibling logger had handlers.
    root_logger = logging.getLogger()
    root_logger.setLevel(logging.INFO)
    root_logger.handlers.clear()

    fmt = logging.Formatter(
        "%(asctime)s | %(levelname)-7s | %(name)s | %(message)s", "%Y-%m-%d %H:%M:%S"
    )

    file_handler = logging.FileHandler(log_path, encoding="utf-8")
    file_handler.setFormatter(fmt)
    root_logger.addHandler(file_handler)

    stream_handler = logging.StreamHandler(sys.stdout)
    stream_handler.setFormatter(fmt)
    root_logger.addHandler(stream_handler)

    logger = logging.getLogger(name)
    logger.setLevel(logging.INFO)

    logger.info("=== START %s ===", name)
    logger.info("Python: %s | Platform: %s", sys.version.split()[0], platform.platform())
    logger.info("Log file: %s", log_path)
    logger._trustworthy_start_time = time.time()  # type: ignore[attr-defined]
    logger._trustworthy_log_path = log_path  # type: ignore[attr-defined]
    return logger


def log_peak_memory(logger: logging.Logger) -> float | None:
    """Log and return the current process's peak RSS in MB, if available."""
    if psutil is None:
        logger.warning("psutil not installed; skipping peak-memory logging")
        return None
    proc = psutil.Process()
    mem_mb = proc.memory_info().rss / (1024**2)
    logger.info("Current RSS memory: %.1f MB", mem_mb)
    return mem_mb


def log_run_footer(logger: logging.Logger) -> None:
    """Log elapsed runtime and a closing marker. Call at the end of a script."""
    start = getattr(logger, "_trustworthy_start_time", None)
    elapsed = time.time() - start if start else float("nan")
    log_peak_memory(logger)
    logger.info("Elapsed runtime: %.2f s", elapsed)
    logger.info("=== END %s ===", logger.name)
