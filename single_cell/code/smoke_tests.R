# Synthetic tests

scripts <- list.files(repo,pattern='[.]R$',recursive=TRUE,full.names=TRUE)
for (p in scripts) parse(file=p,encoding='UTF-8')
load_code('signed_rank.R')
stopifnot(exact_signed_rank(rep(1,6))==.03125,exact_signed_rank(c(-1,1,0))==1,
          exact_signed_rank(rep(0,6))==1,exact_signed_rank(1:5)==.0625)
plan <- read.delim(file.path(repo,'config','plots.tsv'))
stopifnot(!anyDuplicated(plan$stem),all(plan$width_mm>0),all(plan$height_mm>0),
          sum(plan$all)==65L,sum(plan$main)==15L,sum(plan$supp)==50L,
          sum(plan$partial)==50L,sum(plan$qc)==3L,all(plan$main+plan$supp==plan$all))
map <- read.delim(file.path(repo,'config','table_map.tsv'))
stopifnot(!anyDuplicated(map$input),!anyDuplicated(map$export),nrow(map)==28)
load_code('validation.R')
tmp <- tempfile('fig2-probe-'); dir.create(tmp)
local({
  on.exit(unlink(tmp,recursive=TRUE))
  p <- data.frame(stem='size',width_mm=25.4,height_mm=50.8)
  pdf(file.path(tmp,'size.pdf'),width=1,height=2)
  grid::grid.points(.5,.5)
  dev.off()
  png(file.path(tmp,'size.png'),width=100,height=200)
  grid::grid.points(.5,.5)
  dev.off()
  stopifnot(all(inspect_plots(tmp,p,100)$ok),
            inherits(try(inspect_plots(tmp,p,120),silent=TRUE),'try-error'))
})
message('PASS: ',length(scripts),' R files parsed, exact tests, plot plan, table map and image-size checks')
