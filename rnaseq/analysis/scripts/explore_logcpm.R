# logcpm for rnaseq/analysis/scripts/explore.R, as edgeR's guide writes it for tximport's import: the lengths enter as the
# offset of DGEListFromTximport, kept through filterByExpr's subset (on the design of the roles); TMM factors; log2 CPM
# with edgeR's prior count, which uses the offset.
explore_transform <- function(txi, design) {
  y <- edgeR::DGEListFromTximport(txi)
  y <- edgeR::normLibSizes(y[edgeR::filterByExpr(y, design), , keep.lib.sizes = FALSE], method = 'TMM')
  list(values = edgeR::cpm(y, log = TRUE), packages = 'edgeR',
       record = list(name = 'logcpm', steps = 'DGEListFromTximport (lengths as offset), filterByExpr, TMM, cpm(log = TRUE)', unit = 'log2 CPM'))
}
