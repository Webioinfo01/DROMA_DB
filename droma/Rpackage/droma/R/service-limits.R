# Admission and execution bounds for the hosted API. Pure R analysis functions
# are unchanged; direct HTTP callers must not jump ahead of queued screens.
.droma_request_client <- function(req) {
  peer <- tolower(as.character(req$REMOTE_ADDR %||% "unknown"))
  forwarded <- tolower(as.character(req$HTTP_X_REAL_IP %||% ""))
  valid <- nzchar(forwarded) && nchar(forwarded) <= 45L &&
    grepl("^[0-9a-f:.]+$", forwarded) && grepl("[.:]", forwarded)
  if (peer %in% c("127.0.0.1", "::1", "::ffff:127.0.0.1") && valid) forwarded else peer
}

.droma_task_read_client <- function(req) {
  # The independent admin monitor is a local trusted process. nginx strips
  # forged public probe flags before forwarding them to this listener.
  if ((req$REMOTE_ADDR %||% "") %in% c("127.0.0.1", "::1") &&
      identical(req$HTTP_X_DROMA_MONITOR, "1")) return(NULL)
  .droma_request_client(req)
}

.droma_sync_max_seconds <- function() 120

.droma_sync_screen <- function(expr, client = NULL) {
  if (length(.droma_tasks_active())) {
    .droma_task_refuse("droma_task_busy",
      "Screens are queued; use POST /api/tasks or retry after the queue clears")
  }
  .droma_task_admit(client)
  setTimeLimit(cpu = Inf, elapsed = .droma_sync_max_seconds(), transient = TRUE)
  on.exit(setTimeLimit(cpu = Inf, elapsed = Inf, transient = FALSE), add = TRUE)
  force(expr)
}
