process DescribeProvenance {

    label 'big_mem'

    publishDir(
        "${params.outputs}/orthology/provenance",
        mode: 'copy',
    )

    input:
    tuple val( taxon_ids ), 
        path( tables, stageAs: 'ranked-????/*' )
    path target_taxonomy, stageAs: 'target_taxonomy.tsv.gz'
    path ortholog_taxonomy, stageAs: 'ortholog_taxonomy.tsv'
    path proteins, stageAs: 'protein.tsv.gz'
    path driver
    val coverage_column

    output:
    path 'orthology-provenance.tsv', emit: summary
    path 'plots/*', emit: plots

    script:
    assert coverage_column in [
        'orthology_pass_coverage',
        'orthology_pass_target_coverage',
        'orthology_pass_ortholog_coverage',
        'orthology_pass_geometric_coverage',
    ]

    def staged = tables instanceof List 
        ? tables 
        : [tables]
    assert staged.size() == taxon_ids.size()
    assert taxon_ids.every { it.toString() ==~ /[0-9]+/ }

    def manifest = staged
        .withIndex()
        .collect { p, i ->
            "('${p}', '${taxon_ids[i]}')"
        }
        .join(',\\n')

    """
    set -euox pipefail

    duckdb -bail << 'EOF'

    SET threads = ${task.cpus};

    CREATE TEMP VIEW partitions AS
        SELECT *
        FROM (VALUES
            ${manifest}
        ) AS t(filename, ortholog_taxon_id);

    CREATE TEMP TABLE hits AS
        SELECT DISTINCT
            COALESCE(h.target_taxon_id, 'Unknown')
                AS target_taxon_id,
            h.target_protein_uniprot_id,
            p.ortholog_taxon_id,
            h.ortholog_uniprot_id,
            h.${coverage_column}::BOOLEAN AS pass_coverage,
            h.orthology_is_best_forward_hit::BOOLEAN AS bh,
            h.orthology_is_restricted_rbh::BOOLEAN AS rbh
        FROM read_csv(
            'ranked-*/*.tsv.gz',
            delim = '\\t',
            header = true,
            all_varchar = true,
            filename = true
        ) AS h
        LEFT JOIN partitions AS p
            ON h.filename = p.filename;

    -- Never silently lose the ortholog taxon assignment.
    SELECT CASE
        WHEN count(*) = 0 THEN 1
        ELSE error('Unmatched orthology partition')
    END
    FROM hits
    WHERE ortholog_taxon_id IS NULL;

    CREATE TEMP TABLE populations AS
        SELECT DISTINCT
            h.target_taxon_id,
            h.target_protein_uniprot_id,
            h.ortholog_taxon_id,
            h.ortholog_uniprot_id,
            p.population
        FROM hits AS h
        CROSS JOIN LATERAL (
            VALUES
                ('All', true),
                ('Coverage', h.pass_coverage),
                ('BH', h.bh),
                ('RBH', h.rbh)
        ) AS p(population, keep)
        WHERE p.keep IS TRUE;

    DROP TABLE hits;

    CREATE TEMP TABLE target_tax AS
        SELECT
            target_taxon_id,
            min(domain) AS domain,
            min(species) AS species,
            CASE
                WHEN count(DISTINCT target_taxon_l1) > 1
                    THEN 'Ambiguous'
                ELSE COALESCE(min(target_taxon_l1), 'Unknown')
            END AS target_taxon_l1,

            CASE
                WHEN count(DISTINCT target_taxon_l2) > 1
                    THEN 'Ambiguous'
                ELSE COALESCE(min(target_taxon_l2), 'Unknown')
            END AS target_taxon_l2

        FROM read_csv(
            '${target_taxonomy}',
            header = true,
            all_varchar = true,
            delim = '\t'
        )
        GROUP BY target_taxon_id;

    CREATE TEMP TABLE ortholog_tax AS
        SELECT
            organism_id AS ortholog_taxon_id,
            min("class") AS ortholog_class,
            min("order") AS ortholog_order
        FROM read_csv(
            '${ortholog_taxonomy}',
            header = true,
            all_varchar = true,
            delim = '\t'
        )
        GROUP BY organism_id;

    CREATE TEMP TABLE summary AS
        SELECT
            p.population,
            p.target_taxon_id,

            count(DISTINCT p.target_protein_uniprot_id)
                AS n_target_proteins,

            count(DISTINCT p.ortholog_taxon_id)
                AS n_ortholog_taxa,

            count(DISTINCT t.ortholog_class)
                AS n_ortholog_classes,

            count(DISTINCT t.ortholog_order)
                AS n_ortholog_orders,

            count(DISTINCT (
                p.ortholog_taxon_id,
                p.ortholog_uniprot_id
            )) AS n_ortholog_proteins,

            count(*) AS n_protein_pairs

        FROM populations AS p

        LEFT JOIN ortholog_tax AS t
            USING (ortholog_taxon_id)

        GROUP BY ALL;

    -- Count EC numbers among the contributing target proteins.
    CREATE TEMP TABLE ec_counts AS
        WITH target_ec AS (
            SELECT DISTINCT
                target_protein_uniprot_id,
                unnest(
                    string_split(target_protein_ec_numbers, ';')
                ) AS ec_number
            FROM read_csv(
                '${proteins}',
                delim = '\\t',
                header = true,
                all_varchar = true
            )
            WHERE target_protein_ec_numbers IS NOT NULL
        ),
        contributing_targets AS (
            SELECT DISTINCT
                population,
                target_taxon_id,
                target_protein_uniprot_id
            FROM populations
        )
        SELECT
            t.population,
            t.target_taxon_id,
            count(DISTINCT e.ec_number)
                FILTER (WHERE e.ec_number != '') AS n_ec_numbers
        FROM contributing_targets AS t
        LEFT JOIN target_ec AS e
            USING (target_protein_uniprot_id)
        GROUP BY ALL;

    COPY (
        SELECT
            s.*,
            COALESCE(e.n_ec_numbers, 0) AS n_ec_numbers,

            COALESCE(t.species, s.target_taxon_id)
                AS target_organism_name,

            COALESCE(t.target_taxon_l1, 'Unknown')
                AS target_taxon_l1,

            COALESCE(t.target_taxon_l2, 'Unknown')
                AS target_taxon_l2,

            NULLIF(s.target_taxon_id, 'Unknown') = '9606'
                AS target_is_human,

            lower(NULLIF(t.domain, '')) = 'bacteria'
                AS target_is_bacteria

        FROM summary AS s

        LEFT JOIN target_tax AS t
            USING (target_taxon_id)

        LEFT JOIN ec_counts AS e
            USING (population, target_taxon_id)

        ORDER BY population, target_taxon_id

    ) TO 'orthology-provenance.tsv' (
        HEADER,
        DELIMITER '\\t'
    );

    EOF

    python "${driver}" orthology-provenance.tsv

    """
}


process describe_provenance {

    tag "${id}"
    label 'big_mem'

    publishDir( 
        "${params.outputs}/orthology", 
        mode: 'copy',
        saveAs: { "${id}.${it}" }
    )

    input:
    tuple val( id ), path( table ), path( cutoff ), path( taxon_table )

    output:
    tuple val( id ), path( 'plots/{ortholog-yield-per-target,target-proportions,target-proportions-no-bacteria}.{csv,png}' ), emit: plots

    script:
    """
    #!/usr/bin/env python

    import os
    import sys
    
    os.makedirs("mpl-tmp")
    os.environ["MPLCONFIGDIR"] = "mpl-tmp"
    
    from carabiner.mpl import figsaver, grid, scattergrid
    import pandas as pd
    pd.options.mode.copy_on_write = True
    import numpy as np
    import seaborn as sns

    figsave = figsaver(
        output_dir="plots",
        format=["png", "svg", "pdf"],
        dpi=600,
    )

    def make_target_ortholog_summary(
        df, 
        query=None
    ):
        if query is not None and isinstance(query, str):
            df = df.query(query)
        target_ortholog_df = (
            df
            [[col for col in df if col.startswith(("target_", "ortholog_"))]]
            .drop_duplicates()
            .groupby(["target_taxon_id", "target_taxon_l1", "target_taxon_l2", "target_organism_name", "target_is_human", "target_is_bacteria"])
            [["target_uniprot_id", "target_ec_number", "ortholog_taxon_id", "ortholog_class", "ortholog_order", "ortholog_uniprot_id"]]
            .nunique()
        )
        return target_ortholog_df

    tax_df = (
        pd.read_csv("${taxon_table}", sep=",")
        .rename(columns={"organism_id": "ortholog_taxon_id"})
        .assign(ortholog_taxon_id=lambda x: x["ortholog_taxon_id"].astype(str))
    )
    tax_df = tax_df.rename(columns={
        col: f"ortholog_{col}" for col in tax_df 
        if not col.startswith("ortholog_")
    })
    df = pd.read_csv("${table}", sep="\\t").assign(ortholog_taxon_id=lambda x: x["ortholog_taxon_id"].astype(str))
    print(f"{df['ortholog_taxon_id'].nunique()=}", file=sys.stderr)
    print(f"{df.shape=}", file=sys.stderr)
    #if df.shape[0] > 50_000_000:
    #    df = df.sample(n=50_000_000, random_state=42)
    df = df.merge(tax_df, how="left")
    print(f"{df['ortholog_taxon_id'].nunique()=}", file=sys.stderr)
    print(f"{df.shape=}", file=sys.stderr)

    with open("${cutoff}", "r") as f:
        cutoff = f.readlines()[0].strip()
    cutoff = float(cutoff)
    print(f"{cutoff=}", file=sys.stderr)
    df["pass_coverage"] = df["target_ortholog_coverage"] >= cutoff
    print(f"{df.shape=}", file=sys.stderr)

    summary_all = make_target_ortholog_summary(df)
    summary_all["group"] = "All"
    print(f"{summary_all.shape=}", file=sys.stderr)
    summary_filtered = make_target_ortholog_summary(df, "pass_coverage")
    summary_filtered["group"] = "Cov. filter"
    print(f"{summary_filtered.shape=}", file=sys.stderr)
    target_ortholog_df = pd.concat([
        summary_all,
        summary_filtered,
    ], axis=0)
    print(f"{target_ortholog_df.shape=}", file=sys.stderr)

    fig, axes = scattergrid(
        target_ortholog_df,
        grid_columns=[col for col in target_ortholog_df if col.startswith("target_")],
        grid_rows=[col for col in target_ortholog_df if col.startswith("ortholog_")],
        log=target_ortholog_df.columns.tolist(),
        grouping="group",
        aspect_ratio=1.4,
    )
    figsave(fig, "ortholog-yield-per-target", df=target_ortholog_df)


    taxonomy_levels = (
        "target_taxon_l1", "target_taxon_l2", "target_is_human", "target_is_bacteria"
    )
    cats_to_count = (
        "target_uniprot_id",
        "ortholog_taxon_id",
        "ortholog_uniprot_id",
    )

    def plot_proportions(summary_df, taxonomy_levels, figname):
        fig, axes = grid(
            ncol=summary_df["group"].nunique(), 
            nrow=len(taxonomy_levels), 
            aspect_ratio=2.5,
        )
        results = []
        for axcol, (gname, g_df) in zip(axes.T, summary_df.groupby("group")):
            for ax, tax in zip(axcol, taxonomy_levels):
                df_grouped = (
                    g_df
                    .groupby(tax)
                    [list(cats_to_count)]
                    .sum()
                )
                df_grouped_norm = df_grouped / df_grouped.sum(axis=0)
                df_grouped_norm = (
                    df_grouped_norm
                    .reset_index()
                    .melt(id_vars=tax)
                    .set_index(["variable", tax])
                )
                results.append(
                    df_grouped
                    .rename(columns={tax: "category_level"})
                    .assign(category=tax)
                )
                df_grouped_norm.unstack().plot.barh(stacked=True, ax=ax)
                ax.set(ylabel="", title=f"{gname} : {tax}")
                sns.move_legend(ax, "upper left", bbox_to_anchor=(1, 1))
        figsave(fig, figname, df=pd.concat(results, axis=0))


    plot_proportions(target_ortholog_df, taxonomy_levels, "target-proportions")
    plot_proportions(
        target_ortholog_df.query("not target_is_bacteria"),
        taxonomy_levels[:-1],
        "target-proportions-no-bacteria",
    )

    """
}
