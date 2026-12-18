# Download the raw data listed in metadata/sources.tsv, check each file
# against metadata/checksums.sha256 and make it read-only.
#
#   Rscript scripts/download_data.R                download missing or wrong files
#   Rscript scripts/download_data.R --verify-only  check only, download nothing

verify_only <- "--verify-only" %in% commandArgs(trailingOnly = TRUE)
options(timeout = 4 * 3600)   # the Seurat object is 3 GB

sources <- read.delim("metadata/sources.tsv", colClasses = "character")

sums_file <- "metadata/checksums.sha256"
recorded <- character()
if (file.exists(sums_file)) {
  lines <- readLines(sums_file)
  lines <- lines[nzchar(lines)]
  recorded <- setNames(sub(" .*", "", lines), sub("^\\S+\\s+", "", lines))
}

sha256 <- function(path) digest::digest(path, algo = "sha256", file = TRUE)

fetch <- function(s) {
  tmp <- tempfile()
  ok <- FALSE
  for (attempt in 1:3) {
    message("Downloading ", s$name, " (attempt ", attempt, " of 3)")
    ok <- tryCatch(download.file(s$url, tmp, mode = "wb", quiet = FALSE) == 0,
                   error = function(e) FALSE)
    if (ok) break
  }
  if (!ok) stop("could not download ", s$url)
  if (s$md5 != "none" && unname(tools::md5sum(tmp)) != s$md5)
    stop("md5 from the provider does not match for ", s$name)

  dir.create(dirname(s$dest), recursive = TRUE, showWarnings = FALSE)
  if (file.exists(s$dest)) { Sys.chmod(s$dest, "0644"); file.remove(s$dest) }
  if (s$unpack == "gunzip") {
    inn <- gzfile(tmp, "rb"); out <- file(s$dest, "wb")
    repeat {
      chunk <- readBin(inn, "raw", 64 * 1024^2)
      if (!length(chunk)) break
      writeBin(chunk, out)
    }
    close(inn); close(out)
  } else {
    file.copy(tmp, s$dest)
  }
  unlink(tmp)
}

new <- character()
for (i in seq_len(nrow(sources))) {
  s <- sources[i, ]
  known <- !is.na(recorded[s$dest])
  ok <- file.exists(s$dest) && known && sha256(s$dest) == recorded[s$dest]
  if (!ok) {
    if (verify_only) stop(s$dest, " is missing or does not match its checksum")
    if (!file.exists(s$dest) || known) fetch(s)
    h <- sha256(s$dest)
    if (!known) new[s$dest] <- h
    else if (h != recorded[s$dest]) stop("checksum does not match for ", s$dest)
  }
  Sys.chmod(s$dest, "0444")
}

if (length(new)) {
  message("No checksum recorded yet. Add these lines to ", sums_file, ":")
  writeLines(paste0(new, "  ", names(new)))
  quit(status = 1)
}
message("OK: all ", nrow(sources), " raw files present, sha256 verified, read-only")
