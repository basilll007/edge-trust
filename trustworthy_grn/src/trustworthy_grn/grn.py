"""GRNBoost2 execution wrapper around Arboreto, with explicit Dask lifecycle management.

Per the study protocol: rows are cells, columns are genes; TFs are the
documented measured TF list; importance is unsigned and must not be
interpreted as causal effect size or as encoding activation/repression.
"""

from __future__ import annotations

import logging
import time
from dataclasses import dataclass

import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)

REQUIRED_COLUMNS = ("TF", "target", "importance")


@dataclass
class GRNRunDiagnostics:
    n_cells: int
    n_genes: int
    n_tfs: int
    n_edges_raw: int
    n_edges_after_selfloop_removal: int
    runtime_seconds: float
    seed: int | None
    n_workers: int


def make_local_dask_client(n_workers: int, threads_per_worker: int = 1, memory_limit: str = "2GB"):
    """Create and return an explicit local Dask client for Arboreto.

    Caller is responsible for calling :func:`close_dask_client` when done.
    """
    from dask.distributed import Client, LocalCluster

    cluster = LocalCluster(
        n_workers=n_workers,
        threads_per_worker=threads_per_worker,
        memory_limit=memory_limit,
        processes=True,
    )
    client = Client(cluster)
    logger.info("Started local Dask cluster: %s", client.dashboard_link)
    return client, cluster


def close_dask_client(client, cluster) -> None:
    """Cleanly close a Dask client and its cluster."""
    try:
        client.close()
    finally:
        cluster.close()
    logger.info("Closed Dask client and cluster.")


def validate_grn_output(result: pd.DataFrame) -> None:
    """Validate that a GRNBoost2 result has the expected schema and is non-empty."""
    if result is None or len(result) == 0:
        raise RuntimeError("GRNBoost2 returned an empty or None result.")
    missing = [c for c in REQUIRED_COLUMNS if c not in result.columns]
    if missing:
        raise RuntimeError(f"GRNBoost2 result missing expected columns: {missing}")
    if result["importance"].isna().all():
        raise RuntimeError("GRNBoost2 result has all-NaN importance values.")


def run_grnboost2(
    expression: np.ndarray,
    gene_names: list[str],
    tf_names: list[str],
    seed: int,
    client=None,
    verbose: bool = True,
) -> tuple[pd.DataFrame, GRNRunDiagnostics]:
    """Run GRNBoost2 via Arboreto on a dense/sparse cells-by-genes matrix.

    Parameters
    ----------
    expression:
        Cells (rows) x genes (columns) expression matrix (dense numpy array;
        callers must densify only the feature-selected submatrix, never the
        full transcriptome, to bound memory use).
    gene_names:
        Column labels for ``expression``.
    tf_names:
        Candidate transcription factors; must be a subset of ``gene_names``.
    seed:
        Deterministic seed forwarded to Arboreto's internal GBM regressors.
    client:
        An existing Dask client. If ``None``, a throwaway local client is
        created and closed internally (see compatibility note below).

    Notes
    -----
    Arboreto 0.1.6 (both the PyPI release and the current `aertslab/arboreto`
    GitHub `master` branch -- there is no newer release) calls
    ``LocalCluster(diagnostics_port=None)`` whenever ``client_or_address`` is
    left as its default ``'local'``. The ``diagnostics_port`` keyword was
    removed from modern `distributed` (this project pins `distributed`
    2026.7.1), so that code path raises ``TypeError: Server.__init__() got an
    unexpected keyword argument 'diagnostics_port'``. Passing an
    externally-constructed ``Client`` instance instead makes Arboreto skip
    that branch entirely (see ``arboreto.algo._prepare_client``), which is
    also the officially documented "explicit client" execution mode. This
    function therefore ALWAYS passes an explicit client -- creating and
    tearing down a throwaway one if the caller did not supply one -- rather
    than ever invoking Arboreto's own default-client code path. See
    ``logs/environment_repair.log`` for the full investigation.
    """
    from arboreto.algo import grnboost2

    unknown_tfs = sorted(set(tf_names) - set(gene_names))
    if unknown_tfs:
        raise ValueError(f"TF names not present among genes: {unknown_tfs[:10]}...")

    owns_client = client is None
    owned_cluster = None
    if owns_client:
        client, owned_cluster = make_local_dask_client(n_workers=1, threads_per_worker=1, memory_limit="2GB")

    try:
        start = time.time()
        result = grnboost2(
            expression_data=expression,
            gene_names=gene_names,
            tf_names=tf_names,
            client_or_address=client,
            seed=seed,
            verbose=verbose,
        )
        runtime = time.time() - start
        n_workers = len(client.nthreads())
    finally:
        if owns_client:
            close_dask_client(client, owned_cluster)

    validate_grn_output(result)

    n_raw = len(result)
    result = result[result["TF"] != result["target"]].copy()
    result.sort_values("importance", ascending=False, inplace=True)
    result.reset_index(drop=True, inplace=True)

    diagnostics = GRNRunDiagnostics(
        n_cells=expression.shape[0],
        n_genes=expression.shape[1],
        n_tfs=len(tf_names),
        n_edges_raw=n_raw,
        n_edges_after_selfloop_removal=len(result),
        runtime_seconds=runtime,
        seed=seed,
        n_workers=n_workers,
    )
    logger.info("GRNBoost2 run complete: %s", diagnostics)
    return result, diagnostics


def top_k_edges(edges: pd.DataFrame, k: int) -> pd.DataFrame:
    """Return the top-``k`` edges by importance (edges must already be sorted desc)."""
    if k > len(edges):
        logger.warning("Requested top_k=%d exceeds available edges (%d); returning all.", k, len(edges))
        return edges.copy()
    return edges.iloc[:k].copy()


def edge_key(edges: pd.DataFrame) -> pd.Series:
    """Return a canonical 'TF->target' string key per edge row."""
    return edges["TF"].astype(str) + "->" + edges["target"].astype(str)
