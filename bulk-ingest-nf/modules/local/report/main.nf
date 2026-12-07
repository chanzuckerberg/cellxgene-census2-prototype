process REPORT {
    label 'small'

    // The report describes a run, so it is published to the run's own place
    // rather than beside the stores. `enabled` has to be a static expression.
    publishDir path: params.report_dir ?: '.', mode: 'copy',
               enabled: params.report_dir as boolean

    input:
    path receipts
    // The report lists every dataset of the manifest, and an ignored INGEST
    // task passes no receipt. The fixed name keeps the manifest apart from the
    // receipts, which take their names from the datasets.
    path manifest, stageAs: 'manifest.jsonl'

    output:
    path 'ingestion_report.json', emit: report

    script:
    """
    ingestion-report.py ${receipts} --manifest ${manifest} --out ingestion_report.json
    """
}
