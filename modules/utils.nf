include { rbh_py } from './snippets.nf'

process StackTables {

    tag "${id}${ 
        (directory && filename) 
        ? " -> ${directory}/${id}.${filename}.gz" 
        : ""  
    }"
    label 'big_mem'
    time '1d'
    stageInMode 'link'

    publishDir( 
        "${params.outputs}/${directory}", 
        mode: 'copy',
        saveAs: { 
            (directory && filename) 
            ? "${directory}/${id}.${filename}.gz" 
            : null 
        },
    )

    input:
    tuple val( id ), path( tables, stageAs: 'table-?????/*' )
    val directory
    val filename

    output:
    tuple val( id ), path( 'stacked.tsv.gz' )

    script:
    """
    #!/usr/bin/env python

    from functools import partial
    from glob import glob
    import gzip

    import pandas as pd

    reader = partial(pd.read_csv, sep="\\t")
    files = glob("table-*/*")

    trial = {f: reader(f, nrows=2) for f in files}
    non_empty = [f for f, df in trial.items() if df.shape[0] > 0]
    if len(non_empty) > 0:
        heads = pd.concat([
            trial[f] for f in non_empty
        ], axis=0)
        all_cols = heads.columns

        with gzip.open("stacked.tsv.gz", "wb") as out:
            for i, f in enumerate(non_empty):
                df = reader(f).reindex(all_cols, axis=1)
                df.to_csv(
                    out, 
                    sep="\\t", 
                    index=False,
                    header=i == 0,
                )
    else:
        pd.DataFrame().to_csv("stacked.tsv.gz", sep="\\t", index=False)
    
    """
}


process MergeTables {

    tag "${id}${ 
        (args.dir && args.filename) 
        ? " -> ${args.dir}/${args.filename}" 
        : ""  
    }"

    publishDir( 
        "${params.outputs}", 
        mode: 'copy',
        saveAs: { 
            (args.dir && args.filename) 
            ? "${args.dir}/${args.filename}" 
            : null },
    )

    input:
    tuple val( id ), 
        path( left, stageAs: 'left-??/*' ), 
        path( right, stageAs: 'right-??/*' )
    val args

    output:
    tuple val( id ), path( 'merged' )

    script:
    def full_key = args.key.join('", "')
    def do_retain = args.retain ? "True" : "False"
    def retain_list = args.retain ? "['${args.retain.join("', '")}']" : "[]"
    def partition = groovy.json.JsonOutput.toJson(args.partition ?: [])
    def sort = groovy.json.JsonOutput.toJson(args.sort ?: [])
    """
    #!/usr/bin/env python

    from glob import glob
    from pathlib import Path
    from urllib.parse import quote

    import polars as pl

    def merge(left, right, on, how="inner", **kwargs):
        return left.join(
            right,
            on=on,
            how="full" if how == "outer" else how,
            coalesce=True,
            nulls_equal=True,
            **kwargs,
        )

    
    def scan(x):
        files = []
        for match in sorted(glob(x)):
            path = Path(match)
            if path.is_dir():
                files.extend(str(p) for p in sorted(path.rglob("*.parquet")))
            else:
                files.append(str(path))
        if not files:
            raise ValueError(f"No input files matching {x}")
        if all(p.endswith(".parquet") for p in files):
            return pl.scan_parquet(files, hive_partitioning=True)
        if all(p.endswith((".tsv", ".tsv.gz")) for p in files):
            return pl.scan_csv(files, separator="\\t")
        raise ValueError(f"Unsupported or mixed input formats: {files}")


    df = (
        scan("left-*/*")
        .pipe(
            merge,
            scan("right-*/*"),
            on=["${full_key}"],
            how="${args.how}",
            validate="${args.validate ?: "m:m"}",
        )
    )

    if ${do_retain}:
        df = df.select(${retain_list})
    
    partition = ${partition}
    sort = ${sort}
    df = df.unique()
    if sort:
        df = df.sort(sort)

    root = Path("merged")
    root.mkdir()
    if not partition:
        df.sink_parquet(root / "data.parquet", compression="zstd")
    else:
        frame = df.collect()
        if frame.is_empty():
            frame.write_parquet(root / "data.parquet", compression="zstd")
        else:
            partitioned_df = frame.partition_by(
                partition, 
                as_dict=True, 
                include_key=False,
            )
            for values, group in partitioned_df.items():
                directory = root
                for key, value in zip(partition, values):
                    encoded = "__HIVE_DEFAULT_PARTITION__" if value is None else quote(str(value), safe="")
                    directory /= f"{key}={encoded}"
                directory.mkdir(parents=True, exist_ok=True)
                group.write_parquet(directory / "data.parquet", compression="zstd")

    """
}


process merge_tox_gnomad {

    tag "${targets}:${proteins}:${tox}:${gnomad}"

    publishDir( 
        "${params.outputs}/toxicity", 
        mode: 'copy',
    )

    input:
    path( targets )
    path( proteins )
    path( tox )
    path( gnomad )
    val how

    output:
    path( 'target-tox-gnomad.tsv.gz' )

    script:
    """
    #!/usr/bin/env python

    import polars as pl

    def merge(left, right, on, how="inner", **kwargs):
        return left.join(
            right,
            on=on,
            how="full" if how == "outer" else how,
            coalesce=True,
            nulls_equal=True,
            **kwargs,
        )


    (
        pl.scan_parquet("${targets}/**/*.parquet", hive_partitioning=True)
        .filter(pl.col("target_taxon_id") == 9606)
        .pipe(
            merge,
            pl.scan_parquet("${proteins}/**/*.parquet", hive_partitioning=True),
            on=["target_chembl_id"],
            how="${how}",
            validate="1:m",
        )
        .pipe(
            merge,
            pl.scan_csv("${tox}", separator="\\t"),
            on=["target_chembl_id"],
            how="${how}",
            validate="m:m",
        )
        .unique()
        .with_columns(
            pl.when(
                pl.col("target_protein_taxon_matches") == True
            )
            .then(
                pl.col("target_protein_current_uniprot_id")
            )
            .otherwise(None)
            .alias("_gnomad_uniprot_id")
        )
        .join(
            pl.scan_csv(
                "${gnomad}",
                separator="\\t",
            )
            .rename({
                "target_protein_uniprot_id":
                    "_gnomad_uniprot_id",
            }),
            on="_gnomad_uniprot_id",
            how="full" if "${how}" == "outer" else "${how}",
            validate="m:1",
            coalesce=True,
            nulls_equal=False,
        )
        .drop("_gnomad_uniprot_id")
        .unique()
        .sink_csv(
            "target-tox-gnomad.tsv.gz",
            separator="\\t",
            compression="gzip",
        )
    )
    
    """
}


process filter_target_list {

    tag "${id}: LOEUF ≤ ${min_loeuf}, ID > ${min_identity}"

    publishDir( 
        "${params.outputs}/targets/conserved-hits", 
        mode: 'copy',
        saveAs: { "${id}.${it}" }
    )

    input:
    tuple val( id ), path( table ), path( min_coverage )
    val min_loeuf
    val min_identity

    output:
    tuple val( id ), path( 'conserved_hits.tsv.gz' )

    script:
    """
    #!/usr/bin/env python
    import pandas as pd

    with open("${min_coverage}", "r") as f:
        COVERAGE_CUTOFF = float(f.readlines()[0])

    ${rbh_py()}

    mammalia = "Mammalia"
    df = pd.read_csv("${table}", sep="\\t")

    potentially_toxic_targets = set(
        df
        .query(
            "target_taxon_id == 9606 "
            "and (LOEUF <= ${min_loeuf} or LOEUF.isna()) "
            "and target_ortholog_identity > ${min_identity} "
            "and target_ortholog_coverage > @COVERAGE_CUTOFF"
        )
        ["ortholog_uniprot_id"]
        .unique()
    )

    (
        df
        .assign(
            potentially_toxic=lambda x: (
                x["ortholog_uniprot_id"]
                .isin(potentially_toxic_targets)
            ),
            ortholog_taxon_id="${id}",
        )
        .pipe(best_reciprocal_hits)
        .drop_duplicates()
        .query(
            "(target_taxon_id == 9606 or target_taxon_l2 != @mammalia) "
            "and target_ortholog_identity > ${min_identity} "
            "and target_ortholog_coverage > @COVERAGE_CUTOFF "
        )
        .to_csv("conserved_hits.tsv.gz", sep="\\t", index=False)
    )
    
    """
}

process make_rbh_matrix {

    tag "${id}"
    label 'big_mem'

    publishDir( 
        "${params.outputs}/targets", 
        mode: 'copy',
        saveAs: { "${id}.${it}" }
    )

    input:
    tuple val( id ), path( table ), path( taxonomy )

    output:
    tuple val( id ), path( 'rbh.tsv.gz' ), emit: table
    tuple val( id ), path( 'rbh_m.tsv.gz' ), emit: matrix
    tuple val( id ), path( 'rbh_m_coverage.tsv.gz' ), emit: matrix_coverage
    tuple val( id ), path( 'rbh_m.rowdata.tsv.gz' ), emit: row_data
    tuple val( id ), path( 'rbh_m.coldata.tsv.gz' ), emit: col_data

    script:
    """
    #!/usr/bin/env python
    import numpy as np
    import pandas as pd
    from scipy.stats import entropy


    def _normalise(x, axis):
        # Returns proportions along `axis`, and a mask of slices where the statistic is defined:
        # at least two entries and a positive total. Undefined slices are reported as NaN.
        x = np.asarray(x, dtype=float)
        total = x.sum(axis=axis, keepdims=True)
        defined = (total > 0) & np.isfinite(total) & (x.shape[axis] > 1)
        with np.errstate(divide="ignore", invalid="ignore"):
            p = np.where(defined, x / np.where(defined, total, 1.), 0.)
        return p, defined


    def _entropy(x, axis=0, unnorm=False):
        axis_kwargs = {"axis": axis, "keepdims": True}
        p, defined = _normalise(x, axis)
        H = entropy(p, **axis_kwargs)  # nats
        if not unnorm and p.shape[axis] > 1:
            H = H / np.log(p.shape[axis])  # normalise by the maximum, ln(n)
        return np.where(defined, H, np.nan)


    def sparsity_index(x, axis=0):
        axis_kwargs = {"axis": axis, "keepdims": True}
        p, defined = _normalise(x, axis)
        n = p.shape[axis]
        sqrt_n = np.sqrt(n)
        with np.errstate(divide="ignore", invalid="ignore"):
            index = (
                sqrt_n - np.linalg.norm(p, 1, **axis_kwargs) 
                / np.linalg.norm(p, 2, **axis_kwargs)
            ) / (sqrt_n - 1.)
        return np.where(defined, index, np.nan)
        


    ${rbh_py()}


    def pivot_to_matrix(rbh, values):
        return (
            rbh
            .assign(ortholog_taxon_id=lambda x: x["ortholog_taxon_id"].astype(str))
            .groupby(["target_uniprot_id", "ortholog_taxon_id"])
            .tail(1)
            .drop_duplicates()
            .pivot(
                index="target_uniprot_id",
                columns="ortholog_taxon_id",
                values=values,
            )
            .fillna(0.)
        )


    df = pd.read_csv("${table}", sep="\\t")

    rbh = best_reciprocal_hits(df)
    rbh.to_csv("rbh.tsv.gz", sep="\\t", index=False)
    rbh_m = pivot_to_matrix(rbh, "target_ortholog_identity")
    rbh_m.to_csv("rbh_m.tsv.gz", sep="\\t", index=True)
    rbh_m_cov = pivot_to_matrix(rbh, "target_ortholog_coverage")
    rbh_m_cov.to_csv("rbh_m_coverage.tsv.gz", sep="\\t", index=True)

    tax_df = (
        pd.read_csv("${taxonomy}")
        .rename(columns={"organism_id": "taxon_id"})
    )
    rbh_col_data = (
        tax_df
        .rename(columns={col: f"ortholog_{col}" for col in tax_df})
        .assign(ortholog_taxon_id=lambda x: x["ortholog_taxon_id"].astype(str))
        .set_index("ortholog_taxon_id")
        .loc[rbh_m.columns.get_level_values("ortholog_taxon_id")]
    )
    rbh_col_data.to_csv("rbh_m.coldata.tsv.gz", sep="\\t")
    rbh_row_data = (
        df
        [[col for col in df if col.startswith("target_") and not "_ortholog_" in col]]
        .drop_duplicates()
        .groupby("target_uniprot_id")
        .tail(1)
        .set_index("target_uniprot_id")
        .loc[rbh_m.index]
        .assign(
            entropy=_entropy(rbh_m, axis=1),
            sparsity=sparsity_index(rbh_m, axis=1),
            mean_conservation=rbh_m.values.mean(axis=1),
            median_conservation=np.median(rbh_m.values, axis=1),
        )
    )
    rbh_row_data.to_csv("rbh_m.rowdata.tsv.gz", sep="\\t")
    
    """
}
