# The arguments of an analysis engine as its rule passes them (common/models.smk): source it after defining fail(), then
#   args <- read_args(known, required)   # a named list; stops on a flag not --<key>=<value> of `known`, one given twice, or a missing `required`
read_args <- function(known, required) {
  argv <- commandArgs(trailingOnly = TRUE)
  m <- regmatches(argv, regexec('^--([A-Za-z][A-Za-z0-9_]*)=(.+)$', argv))
  bad <- argv[lengths(m) == 0 | !vapply(m, `[`, '', 2) %in% known]
  if (length(bad)) fail('not one of --', paste(known, collapse = '=, --'), '=: ', paste(bad, collapse = ' '))
  args <- setNames(lapply(m, `[`, 3), vapply(m, `[`, '', 2))
  if (anyDuplicated(names(args))) fail('given twice: --', names(args)[duplicated(names(args))][1])
  if (length(missing <- setdiff(required, names(args)))) fail('missing --', paste(missing, collapse = ', --'))
  args
}
as_list <- function(value) if (is.null(value)) character() else strsplit(value, ',', fixed = TRUE)[[1]]
