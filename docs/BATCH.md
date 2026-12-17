# Framed batch output

Use `batch --framed` with a version 1 manifest to include a type and a
completion row per request. The output is tab-separated.

| Event | Fields |
| --- | --- |
| Count | request ID, `count`, decimal count |
| Exists | request ID, `exists`, zero or one |
| Hit | request ID, `hit`, original tab-separated payload |
| Complete | request ID, `complete` |

A query without hits emits only its completion row. If a later request
fails, previous output may already have been written. Check the process
exit code before treating the batch as complete. Completion rows delimit
successfully processed requests. They do not guarantee a successful final
output flush. Use unique request IDs if a downstream workflow correlates
rows by ID.

## Per-command diagnostics

--stats-file PATH writes one JSON object to a new path even under --quiet. The report covers execution after argument parsing, including compression and final stdout flush. It contains the resolved random seed, explicitly requested policies, worker and memory statistics, success and an escaped error on failure. Use a separate path for each invocation. Invalid CLI syntax, missing parent directories, preexisting destinations and failures to publish the report can prevent its creation.
