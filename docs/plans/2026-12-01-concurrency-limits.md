# Concurrent-use limits and fair queueing

**Goal:** Host anonymous web and MCP use on the shared 2-core, 3.6 GB server
with bounded work, FIFO screens and a homepage independent of computation.

## Implemented design

- The existing R task store owns one running slot and twenty waiting slots.
  Submission order uses a sequence counter. Terminal paths share cleanup,
  eight retained results and promotion of the next waiter.
- Single Batch, Advanced and Cross use this queue from both web and MCP.
  Advanced keeps its sliced computation. Single Batch and Cross are one
  slice; statistical functions and results remain unchanged.
- Per source IP: two unfinished tasks and ten new screens per rolling
  minute. nginx supplies the original address; MCP passes it to loopback R.
  Direct non-loopback callers cannot override their address with a header.
  NAT users share quotas. Only a task's submitting client can cancel it;
  deduplication is limited to that same client.
- Runtime is measured monotonically from taking the slot, excluding the
  queue wait. The R deadline is 600 s, with interrupt checks and slice
  boundaries. Non-interruptible native code may overrun until it returns.
- Legacy synchronous screen/enrichment HTTP routes refuse new work while
  queued screens are active. Idle synchronous work gets a 120 s R deadline;
  nginx allows 135 s for the JSON response/connection margin. A proxy
  timeout alone does not interrupt computation.
- MCP bounds total queueing plus execution by its existing 600 s request
  budget, below nginx's 660 s stream timeout, and cancels on expiry.
- nginx serves the complete public site. Deployment renders the installed
  HTML with the existing asset hashes into a complete release, then
  atomically switches `/var/www/droma/current`. Browser revalidation covers
  both hashed and unversioned assets. The API and admin stay private listeners.

## Files and validation

1. `R/tasks.R`, `R/service-limits.R`, `inst/api/plumber.R`: deterministic
   callback tests for FIFO, cancellation, failure, timeout, capacity, client
   quotas and source trust, plus real-data result/export parity tests.
2. `inst/web/site.js`, `mcp/server.py`: submit once, poll status, show queue
   position, preserve formats/source data, propagate cancellation and IP.
   Verify with Node syntax, pytest and two browser contexts.
3. `deploy/server/{nginx.conf,deploy.sh,render-index.R,*.service}`: nginx
   configuration check, deployment smoke, original-IP forwarding, static
   responses during computation, real HTTPS and MCP queue tests.
4. README capability matrix and deployment/MCP documentation describe the
   limits and their practical boundaries. No new tools or statistics.

## Acceptance

- Three distinct clients execute FIFO; waiting work loads no matrices.
- Cancel/error/timeout releases the slot and starts the next task.
- Third outstanding task from one source returns 429. Completed jobs still
  count towards ten starts/minute. Quotas span web and MCP.
- R execution interrupts long R loops; tests explicitly cover native-code
  overruns as a documented limitation, not a hard worker-process kill.
- Homepage/JS/CSS are nginx responses with no dependency on R availability.
- Public MCP still has nineteen tools and consistent PNG/SVG/PDF results.
- Commit, push main/server and deploy the verified commits in this session.
