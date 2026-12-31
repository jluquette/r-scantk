# CREV reader: CREV files are ZIP archives of stored (uncompressed) members.
# Info-ZIP's `zip -0` writes the same layout, with -fz for ZIP64 records.

make_test_crev <- function(zip64=FALSE) {
    skip_if(Sys.which('zip') == '', 'no zip command')
    d <- withr::local_tempdir(.local_envir=parent.frame())
    dir.create(file.path(d, 'refine'))
    calls <- data.table::data.table(chr=c('22', '22'), pos=c(16050075L, 17000000L),
        refnt=c('A', 'C'), altnt=c('G', 'T'), muttype=c('snv', 'snv'), pass=c(TRUE, TRUE))
    data.table::fwrite(calls, file.path(d, 'refine/calls.tsv'), sep='\t')
    burden <- data.table::data.table(muttype=c('snv', 'indel'), burden=c(1234.5, 67.8))
    data.table::fwrite(burden, file.path(d, 'refine/burden.tsv'), sep='\t')
    data.table::fwrite(data.table::data.table(muttype=c('snv', 'indel'), calls=2:1),
        file.path(d, 'refine/summary.tsv'), sep='\t')
    genome <- data.table::data.table(chr='22', pos=1:5000, lysis.fdr=seq(0, 1, length.out=5000))
    # Two gzip members back to back, as BGZF has: both must be read.
    g1 <- file.path(d, 'g1.tsv.gz'); g2 <- file.path(d, 'g2.tsv.gz')
    data.table::fwrite(genome[1:2500], g1, sep='\t', compress='gzip')
    data.table::fwrite(genome[2501:5000], g2, sep='\t', compress='gzip', col.names=FALSE)
    writeBin(c(readBin(g1, 'raw', file.size(g1)), readBin(g2, 'raw', file.size(g2))),
        file.path(d, 'refine/genome.tsv.gz'))
    saveRDS(list(a=1, b='x'), file.path(d, 'refine/genome.rds'))
    writeLines('{"format": "scantk-refine", "cell": "h25", "threads": 4, "chromosomes": [{"chrom": "22"}]}',
        file.path(d, 'refine/manifest.json'))
    writeBin(as.raw(0:255), file.path(d, 'blob.bin'))
    crev <- file.path(d, 'h25.crev')
    members <- c('blob.bin', 'refine/calls.tsv', 'refine/burden.tsv', 'refine/summary.tsv',
        'refine/genome.tsv.gz', 'refine/genome.rds', 'refine/manifest.json')
    withr::with_dir(d, system2('zip', c('-q', '-0', '-X', if (zip64) '-fz', 'h25.crev', members)))
    list(crev=crev, dir=d, members=members, calls=calls, burden=burden, genome=genome)
}

for (z64 in c(FALSE, TRUE)) {
    test_that(paste('crev_members and crev_read read every member', if (z64) '(ZIP64)' else ''), {
        t <- make_test_crev(zip64=z64)
        m <- crev_members(t$crev)
        expect_equal(m$name, t$members)
        expect_equal(m$size, unname(file.size(file.path(t$dir, t$members))))
        con <- file(t$crev, 'rb'); on.exit(close(con))
        for (i in seq_len(nrow(m))) {   # offsets point at the members' bytes
            seek(con, m$offset[i])
            expect_identical(readBin(con, 'raw', m$size[i]),
                readBin(file.path(t$dir, m$name[i]), 'raw', m$size[i]))
        }
        expect_identical(crev_read(t$crev, 'blob.bin'), as.raw(0:255))
        expect_equal(crev_read(t$crev, 'refine/calls.tsv'), t$calls)
        expect_equal(crev_read(t$crev, 'refine/genome.tsv.gz'), t$genome)
        expect_equal(crev_read(t$crev, 'refine/genome.rds'), list(a=1, b='x'))
        expect_equal(crev_read(t$crev, 'refine/manifest.json')$cell, 'h25')
        expect_length(crev_read(t$crev, 'refine/genome.tsv.gz', as='text'), 5001)
        expect_identical(crev_read(t$crev, 'refine/burden.tsv', as='raw'),
            readBin(file.path(t$dir, 'refine/burden.tsv'), 'raw', 1e6))
    })
}

test_that('crev_refine returns the refine tables', {
    t <- make_test_crev()
    r <- crev_refine(t$crev)
    expect_named(r, c('manifest', 'calls', 'burden', 'summary', 'objects'))
    expect_equal(r$burden, t$burden)
    expect_equal(r$manifest$chromosomes[[1]]$chrom, '22')
    expect_equal(crev_refine(t$crev, genome=TRUE)$genome, t$genome)
})

test_that('CREV reader errors are clear', {
    t <- make_test_crev()
    expect_error(crev_read(t$crev, 'refine/nope.tsv'), "no member 'refine/nope.tsv'")
    notzip <- file.path(t$dir, 'refine/calls.tsv')
    expect_error(crev_members(notzip), 'is not a CREV')
    skip_if(Sys.which('zip') == '', 'no zip command')
    deflated <- file.path(t$dir, 'deflated.crev')
    withr::with_dir(t$dir, system2('zip', c('-q', '-X', 'deflated.crev', 'refine/calls.tsv')))
    expect_error(crev_members(deflated), 'is compressed')
    withr::with_dir(t$dir, system2('zip', c('-q', '-0', '-X', 'norefine.crev', 'blob.bin')))
    expect_error(crev_refine(file.path(t$dir, 'norefine.crev')), 'run scantk refine')
})
