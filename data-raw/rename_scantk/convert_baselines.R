# Version 3.0.0 renamed the package scan2 -> scantk and its classes SCAN2 ->
# scantk, summary.SCAN2 -> summary.scantk. The saved test baselines hold
# objects of the old classes, and fitted models (glm) whose formula
# environments have the scan2 namespace as parent. This gives them the new
# class names with from_scan2() and re-parents those environments to the
# scantk namespace. The downstream baselines also hold messages of the
# package, whose "SCAN2 objects" became "scantk objects". Nothing else changes.
# Run from the package root: Rscript data-raw/rename_scantk/convert_baselines.R
pkgload::load_all('.', quiet=TRUE)
ns.new <- asNamespace('scantk')
seen <- new.env()
n.fixed <- 0
reparent <- function(e) {
    if (!is.environment(e) || isNamespace(e) || identical(e, globalenv()) || identical(e, emptyenv()) ||
        identical(e, baseenv()))
        return(invisible())
    key <- format(e)   # <environment: 0x...>: visit each environment once
    if (exists(key, envir=seen, inherits=FALSE)) return(invisible())
    assign(key, TRUE, envir=seen)
    p <- parent.env(e)
    if (isNamespace(p) && environmentName(p) == 'scan2') {
        parent.env(e) <- ns.new
        n.fixed <<- n.fixed + 1
    } else reparent(p)
    for (v in ls(e, all.names=TRUE)) walk(get(v, envir=e))
}
walk <- function(x) {
    if (is.environment(x)) return(reparent(x))
    if (is.function(x)) reparent(environment(x))
    if (isS4(x)) for (s in methods::slotNames(x)) walk(methods::slot(x, s))
    else if (is.list(x)) for (el in x) walk(el)
    for (a in names(attributes(x))) if (!(a %in% c('names', 'class', 'dim', 'dimnames', 'row.names')))
        walk(attr(x, a))
}
fix_messages <- function(x) {
    if (is.character(x) && !is.object(x) || inherits(x, 'recorded_error')) { x[] <- gsub('SCAN2 objects', 'scantk objects', x, fixed=TRUE); return(x) }
    if (is.list(x) && !isS4(x) && !is.data.frame(x))
        for (i in seq_along(x)) if (!is.null(x[[i]])) x[[i]] <- fix_messages(x[[i]])
    x
}
for (f in list.files('tests/testthat/baselines', pattern='\\.rds$', full.names=TRUE)) {
    x <- readRDS(f)
    y <- fix_messages(from_scan2(x))
    n.fixed <- 0
    walk(y)
    if (!identical(x, y) || n.fixed > 0) {
        saveRDS(y, f)
        cat('converted', f, '(', n.fixed, 'environments re-parented )\n')
    }
}
