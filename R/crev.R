# Reading CREV files in R.
#
# A CREV is the per-cell container that the scantk command-line tools write:
# a ZIP archive whose members are all stored uncompressed (gzip/BGZF members
# are compressed by themselves), so every member is one contiguous byte range
# of the file. These functions find a member through the ZIP central
# directory (ZIP64 included) and read only its bytes; nothing else in the
# file is read. A member replaced by a later write (e.g. a rerun of
# `scantk refine`) is no longer in the central directory, so only the current
# version is seen.

#' List the members of a CREV file
#'
#' A CREV is the per-cell file written by the scantk command-line tools
#' (`scantk hc`, `pack`, `refine`). It is a ZIP archive of uncompressed
#' members; this lists them from the archive's central directory.
#'
#' @param crev Path to a `.crev` file.
#' @return A [data.table::data.table] with one row per member: `name`,
#'   `size` (bytes) and `offset` (position of the member's first byte in the
#'   file), in the order the members were written.
#' @family reading CREV files
#' @seealso [crev_read()], [crev_refine()]
#' @export
#' @examples
#' \dontrun{
#' crev_members("4643_neuron1.crev")
#' }
crev_members <- function(crev) {
    con <- file(crev, open='rb')
    on.exit(close(con))
    e <- crev_central_directory(con, crev)
    data.table::data.table(name=e$name, size=e$size,
        offset=vapply(e$local, function(l) crev_data_offset(con, l, crev), numeric(1)))
}

#' Read one member of a CREV file
#'
#' Reads member `member` of a CREV file, as `scantk crev cat` would print it,
#' and returns it in the form its name suggests.
#'
#' @param crev Path to a `.crev` file.
#' @param member Member name, e.g. `"refine/calls.tsv"` (see
#'   [crev_members()]).
#' @param as How to return it. `"auto"` (default) chooses by the name:
#'   `.tsv`, `.tsv.gz`, `.txt` and `.txt.gz` give a table, `.rds` an R object,
#'   `.json` a list, anything else raw bytes. Or one of `"table"`
#'   (a [data.table::data.table] from [data.table::fread()]), `"object"`
#'   ([readRDS()]), `"json"` (a list), `"text"` (a character vector of lines;
#'   gzip and BGZF members are decompressed) or `"raw"` (the bytes, as
#'   stored).
#' @param ... Passed to [data.table::fread()] for `as="table"`. Columns
#'   `chr` and `chrom` are read as character unless `colClasses` is given.
#' @return The member, as described for `as`.
#' @family reading CREV files
#' @seealso [crev_members()], [crev_refine()]
#' @export
#' @examples
#' \dontrun{
#' calls <- crev_read("4643_neuron1.crev", "refine/calls.tsv")
#' }
crev_read <- function(crev, member, as=c('auto', 'table', 'object', 'json', 'text', 'raw'), ...) {
    as <- match.arg(as)
    if (as == 'auto')
        as <- if (grepl('\\.(tsv|txt)(\\.gz)?$', member)) 'table'
              else if (grepl('\\.rds$', member)) 'object'
              else if (grepl('\\.json$', member)) 'json'
              else 'raw'
    con <- file(crev, open='rb')
    on.exit(close(con))
    e <- crev_central_directory(con, crev)
    i <- match(member, e$name)
    if (is.na(i))
        stop(sprintf("no member '%s' in %s (see crev_members())", member, crev), call.=FALSE)
    off <- crev_data_offset(con, e$local[i], crev)
    if (as == 'raw')
        return(crev_read_bytes(con, off, e$size[i]))

    # Everything else goes through a temporary file holding just the member,
    # copied in pieces so that large members are not held twice in memory.
    gz <- crev_is_gzip(con, off, e$size[i])
    tmp <- tempfile(fileext=if (gz) '.gz' else '')
    on.exit(unlink(tmp), add=TRUE)
    crev_copy_range(con, off, e$size[i], tmp)
    switch(as,
        table=crev_fread(tmp, ...),
        object=readRDS(tmp),   # readRDS reads gzip-compressed and plain RDS
        json=yaml::yaml.load_file(tmp),
        text={ tc <- if (gz) gzfile(tmp, 'rt') else file(tmp, 'rt'); on.exit(close(tc), add=TRUE); readLines(tc) })
}

#' Read the results of `scantk refine` from a CREV file
#'
#' `scantk refine` stores its results in the cell's CREV under `refine/`.
#' This reads the small tables at once; the per-site genome table is large
#' and is read only when asked for.
#'
#' @param crev Path to a `.crev` file on which `scantk refine` was run.
#' @param genome If `TRUE`, also read `refine/genome.tsv.gz`, the table of
#'   every candidate and training site with its tests and FDRs (hundreds of
#'   MB in memory for a whole genome).
#' @return A list with `manifest` (the run's settings, timings and per
#'   chromosome summaries), `calls` (the called mutations), `burden` (the
#'   mutation burden estimates), `summary` (counts per mutation type),
#'   `objects` (the genome step's R objects: FDR prior data, burden details,
#'   sensitivity data, depth table and resampling details) and, with
#'   `genome=TRUE`, `genome`.
#' @family reading CREV files
#' @seealso [crev_read()], [crev_members()]
#' @export
#' @examples
#' \dontrun{
#' r <- crev_refine("4643_neuron1.crev")
#' r$burden
#' }
crev_refine <- function(crev, genome=FALSE) {
    have <- crev_members(crev)$name
    if (!('refine/manifest.json' %in% have))
        stop(sprintf("%s has no refine/ results: run scantk refine on it first", crev), call.=FALSE)
    ret <- list(
        manifest=crev_read(crev, 'refine/manifest.json'),
        calls=crev_read(crev, 'refine/calls.tsv'),
        burden=crev_read(crev, 'refine/burden.tsv'),
        summary=crev_read(crev, 'refine/summary.tsv'),
        objects=crev_read(crev, 'refine/genome.rds'))
    if (genome)
        ret$genome <- crev_read(crev, 'refine/genome.tsv.gz')
    ret
}


# Chromosome columns (chr, chrom) are read as character, as everywhere in
# scantk, so that "22" and "chr22" tables behave the same.
crev_fread <- function(path, ...) {
    args <- list(...)
    if (is.null(args$colClasses)) {
        chrcols <- intersect(c('chr', 'chrom'), colnames(data.table::fread(path, nrows=0)))
        if (length(chrcols) > 0)
            args$colClasses <- list(character=chrcols)
    }
    do.call(data.table::fread, c(list(path), args))
}

# ---- ZIP internals ---------------------------------------------------------

# Little-endian unsigned integer from raw bytes, as a double (exact to 2^53).
crev_le <- function(b) sum(as.numeric(b) * 256^(seq_along(b) - 1))

crev_read_bytes <- function(con, offset, n) {
    seek(con, offset, origin='start')
    b <- readBin(con, 'raw', n)
    if (length(b) != n)
        stop('CREV file is truncated', call.=FALSE)
    b
}

crev_copy_range <- function(con, offset, n, path, chunk=64 * 2^20) {
    out <- file(path, open='wb')
    on.exit(close(out))
    seek(con, offset, origin='start')
    left <- n
    while (left > 0) {
        b <- readBin(con, 'raw', min(left, chunk))
        if (length(b) == 0)
            stop('CREV file is truncated', call.=FALSE)
        writeBin(b, out)
        left <- left - length(b)
    }
}

crev_is_gzip <- function(con, offset, n)
    n >= 2 && identical(crev_read_bytes(con, offset, 2), as.raw(c(0x1f, 0x8b)))

# The central directory: list(name, size, local), live members only.
crev_central_directory <- function(con, path) {
    bad <- function(why) stop(sprintf('%s is not a CREV (ZIP) file: %s', path, why), call.=FALSE)
    fsize <- file.size(path)
    # End of central directory record: 22 bytes plus a comment of up to 64 KB.
    tail.n <- min(fsize, 22 + 65535)
    tl <- crev_read_bytes(con, fsize - tail.n, tail.n)
    sig <- as.raw(c(0x50, 0x4b, 0x05, 0x06))
    pos <- NA
    for (p in seq(tail.n - 21, 1)) {
        if (tl[p] == sig[1] && identical(tl[p:(p + 3)], sig)) { pos <- p; break }
    }
    if (is.na(pos)) bad('no end of central directory record')
    eocd <- fsize - tail.n + pos - 1
    n <- crev_le(tl[pos + 10:11])
    cd.size <- crev_le(tl[pos + 12:15])
    cd.off <- crev_le(tl[pos + 16:19])
    if (n == 0xffff || cd.size == 0xffffffff || cd.off == 0xffffffff) {
        # ZIP64: locator just before the EOCD record points to the ZIP64 EOCD.
        loc <- crev_read_bytes(con, eocd - 20, 20)
        if (!identical(loc[1:4], as.raw(c(0x50, 0x4b, 0x06, 0x07)))) bad('no ZIP64 locator')
        z <- crev_read_bytes(con, crev_le(loc[9:16]), 56)
        if (!identical(z[1:4], as.raw(c(0x50, 0x4b, 0x06, 0x06)))) bad('no ZIP64 end record')
        n <- crev_le(z[33:40])
        cd.size <- crev_le(z[41:48])
        cd.off <- crev_le(z[49:56])
    }
    cd <- crev_read_bytes(con, cd.off, cd.size)
    name <- character(n); size <- numeric(n); local <- numeric(n)
    p <- 1
    for (i in seq_len(n)) {
        if (!identical(cd[p:(p + 3)], as.raw(c(0x50, 0x4b, 0x01, 0x02)))) bad('bad central directory entry')
        method <- crev_le(cd[p + 10:11])
        csize <- crev_le(cd[p + 20:23])
        usize <- crev_le(cd[p + 24:27])
        nl <- crev_le(cd[p + 28:29]); xl <- crev_le(cd[p + 30:31]); cl <- crev_le(cd[p + 32:33])
        loc <- crev_le(cd[p + 42:45])
        name[i] <- rawToChar(cd[p + 46 + seq_len(nl) - 1])
        x <- p + 46 + nl
        xend <- x + xl
        while (x + 4 <= xend) {   # ZIP64 extra field: the 64-bit values that are 0xffffffff above
            id <- crev_le(cd[x + 0:1]); len <- crev_le(cd[x + 2:3]); v <- x + 4
            if (id == 1) {
                if (usize == 0xffffffff) { usize <- crev_le(cd[v + 0:7]); v <- v + 8 }
                if (csize == 0xffffffff) { csize <- crev_le(cd[v + 0:7]); v <- v + 8 }
                if (loc == 0xffffffff) { loc <- crev_le(cd[v + 0:7]); v <- v + 8 }
            }
            x <- x + 4 + len
        }
        if (method != 0)
            bad(sprintf("member '%s' is compressed; CREV members are stored", name[i]))
        size[i] <- usize
        local[i] <- loc
        p <- xend + cl
    }
    list(name=name, size=size, local=local)
}

# First byte of a member's data: after its local header (30 bytes, the name
# and the local extra field, whose length can differ from the central one).
crev_data_offset <- function(con, local, path) {
    h <- crev_read_bytes(con, local, 30)
    if (!identical(h[1:4], as.raw(c(0x50, 0x4b, 0x03, 0x04))))
        stop(sprintf('%s: bad local header at %.0f', path, local), call.=FALSE)
    local + 30 + crev_le(h[27:28]) + crev_le(h[29:30])
}
