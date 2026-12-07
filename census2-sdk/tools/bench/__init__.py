"""The store-count benchmark and the filter benchmark.

`catalogs` writes catalogs of N stores, `run` runs one query and prints one JSON
record, and `matrix` runs each combination in a new process. `filters` names the
queries of the filter benchmark, and `micro` times the evaluation of a filter and
the catalog test.
"""
