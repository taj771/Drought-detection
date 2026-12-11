# Cached web requests for the step 1 pulls (NASS, BEA, USDM)
# Every response is saved to a file under raw/. If the file exists, it is read
# instead of calling the API, so reruns are fast and do not depend on the service.
# API keys travel as query parameters; they are never written to file names, logs
# or cached files (BEA echoes the key inside every response, so bodies are scrubbed).

library(httr2)

# Fetch url + query into cache_file (or reuse it). Returns the file path.
#   query:  named list; a vector value is sent as a repeated parameter
#   redact: secret strings to blank out of the saved body and of error messages
#   check:  function(body_text) returning NULL if the body is good, or an error
#           message; a bad body is never cached (some APIs send errors with HTTP 200)
#   binary: TRUE for zip and other binary downloads (no scrubbing or check)
#   timeout_s: give up on one attempt after this many seconds, then retry
req_cached <- function(url, query, cache_file, accept = "application/json",
                       redact = character(0), check = NULL, binary = FALSE,
                       min_interval_s = 1, max_tries = 5, timeout_s = 300) {
  if (file.exists(cache_file) && file.size(cache_file) > 0) return(cache_file)
  dir.create(dirname(cache_file), recursive = TRUE, showWarnings = FALSE)
  scrub <- function(x) {
    for (s in redact[nzchar(redact)]) x <- gsub(s, "REDACTED", x, fixed = TRUE)
    x
  }

  req <- request(url) |>
    req_url_query(!!!query, .multi = "explode") |>
    req_headers(Accept = accept) |>
    req_throttle(rate = 1 / min_interval_s) |>
    req_retry(max_tries = max_tries, retry_on_failure = TRUE, backoff = function(i) 10 * i) |>
    req_timeout(timeout_s) |>
    req_error(is_error = function(resp) FALSE)

  resp <- tryCatch(req_perform(req),
                   error = function(e) stop(scrub(conditionMessage(e)), call. = FALSE))
  if (resp_status(resp) >= 400) {
    stop("HTTP ", resp_status(resp), " from ", url, ": ",
         scrub(substr(resp_body_string(resp), 1, 300)), call. = FALSE)
  }

  # Write to a temporary name first so a broken download never looks cached
  tmp <- paste0(cache_file, ".part")
  if (binary) {
    writeBin(resp_body_raw(resp), tmp)
  } else {
    body <- scrub(resp_body_string(resp, encoding = "UTF-8"))
    if (!is.null(check)) {
      msg <- check(body)
      if (!is.null(msg)) stop("Bad response from ", url, ": ", msg, call. = FALSE)
    }
    writeLines(body, tmp, useBytes = TRUE)
  }
  file.rename(tmp, cache_file)
  cache_file
}

# Date a cached file was downloaded, used as source_vintage
file_date <- function(path) format(file.mtime(path), "%Y-%m-%d")
