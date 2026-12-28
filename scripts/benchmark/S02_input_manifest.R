# record which input files an analysis was run on: name, size, md5 and modification date of every file in data/raw
# Rscript scripts/benchmark/S02_input_manifest.R   (from the project root; writes data/external/raw_file_manifest.csv)
raw_dir <- Sys.getenv("BENCH_RAW_DIR", "data/raw")
out <- Sys.getenv("BENCH_MANIFEST", "data/external/raw_file_manifest.csv")
f <- list.files(raw_dir, full.names = TRUE)
f <- f[!dir.exists(f)]
if (!length(f)) stop("No files in ", raw_dir)
info <- file.info(f)
m <- data.frame(file = basename(f), bytes = info$size,
                modified = format(info$mtime, "%Y-%m-%d"),
                md5 = unname(tools::md5sum(f)))
write.csv(m[order(m$file), ], out, row.names = FALSE, quote = FALSE)
message(nrow(m), " files listed in ", out)
