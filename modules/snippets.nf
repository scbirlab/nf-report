/*
 * Python snippets shared by several processes. Each function returns code that
 * is interpolated into a process script (indented to match its callers).
 */

def _indented( String code, int spaces = 4 ) {
    // drop trailing whitespace first so the closing quotes' indent doesn't count
    return code.replaceAll( /\s+$/, "" ).stripIndent().trim().readLines().join( "\n" + ( " " * spaces ) )
}


// LEGACY best reciprocal hits: best ortholog per target per taxon, then best target per ortholog.
// This is a sequential filter, not a true reciprocal best hit (see hit_ranks_py for the annotation
// that replaces it). It is still used for downstream selection until that is migrated.
def rbh_py() {
    return _indented("""
        def best_reciprocal_hits(df):
            return (
                df
                .sort_values("bit_score")
                .groupby(["target_taxon_id", "target_uniprot_id", "ortholog_taxon_id"])
                .tail(1)
                .groupby(["target_taxon_id", "ortholog_taxon_id", "ortholog_uniprot_id"])
                .tail(1)
            )
    """)
}


def user_agent() {
    return "-A 'scbirlab-nf-report/0.4 (+https://scbirlab.org; contact: eachan.johnson@crick.ac.uk)'"
}
