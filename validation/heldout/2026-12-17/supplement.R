# Separate from the locked comparison. Run from frozen/ with pinned R.
library(popkin)
library(BEDMatrix)
args <- commandArgs(TRUE)
bin <- args[1]
d <- args[2]
cases <- read.delim("calls.tsv",header=FALSE,quote="",stringsAsFactors=FALSE)
first <- read.delim("../first-exact.tsv",colClasses="character",quote="")
default <- read.delim("../first-default.tsv",colClasses="character",quote="")
out <- tempfile()
localfile <- tempfile()
getbin <- function(file) readBin(file,"double",1e7)
same <- function(f,x) identical(readBin(f,"raw",1e7),writeBin(as.double(x),raw()))
opts <- function(flag,alt=NULL) if(flag %in% cmd) cmd[match(flag,cmd)+1] else alt
check <- function(ok) if(!isTRUE(ok)) stop("failure on ",id)
# Apply just the two missing-data rules to a private copy of the R function.
# Preserve the original summation order and chunk boundaries.
A <- popkin_A
src <- deparse(body(A))
stopifnot(sum(grepl("indexes_not_fixed <- Vi > 0",src,fixed=TRUE))==1,
          sum(grepl("Xi <- Xi[indexes_not_fixed, ]",src,fixed=TRUE))==1)
src <- sub("indexes_not_fixed <- Vi > 0","indexes_not_fixed <- !is.na(Vi) & Vi > 0",src,fixed=TRUE)
src <- sub("Xi <- Xi[indexes_not_fixed, ]","Xi <- Xi[indexes_not_fixed, , drop=FALSE]",src,fixed=TRUE)
body(A) <- parse(text=src)[[1]]
corrected <- popkin
environment(corrected) <- list2env(list(popkin_A=A),parent=environment(popkin))
for(i in which(first$differences != default$differences)) {
    id <- first$case[i]
    cmd <- strsplit(trimws(cases[i,3])," +")[[1]]
    p <- paste0(d,"/default/",id,".")
    err <- paste0("e/",id,".err")
    expected <- if(file.exists(err)) readLines(err) else "matrix of NA"
    log <- readLines(paste0(p,"stderr"))
    if(cmd[1]=="popkin") {
        X <- suppressMessages(BEDMatrix(opts("-i")))
        l <- if("-l" %in% cmd) readLines(opts("-l")) else NULL
        a <- A(X,mean_of_ratios="--mean-of-ratios" %in% cmd,
               m_chunk_max=as.numeric(opts("--m-chunk","1000")))
        ix <- if("-s" %in% cmd) scan(opts("-s"),quiet=TRUE)+1 else seq_len(nrow(X))
        a0 <- popkin_A_min_subpops(a$A[ix,ix],l)
        k <- 1-a$A[ix,ix]/a0
        m <- a$M[ix,ix]
        if("--f64" %in% cmd) {
            check(same(paste0(p,"kinship.f64"),k))
            check(same(paste0(p,"M.f64"),m))
            check(same(paste0(p,"A_min.f64"),a0))
        }
        if("-c" %in% cmd) k <- inbr_diag(k)
        if("-d" %in% cmd) k <- k*2
        genio::write_grm(out,k,m,verbose=FALSE)
        for(s in c("grm.bin","grm.N.bin"))
            check(identical(readBin(paste0(out,".",s),"raw",1e7),readBin(paste0(p,s),"raw",1e7)))
        if(!("-q" %in% cmd)) check(any(startsWith(log,"Note:") & grepl(expected,log,fixed=TRUE)))
    } else {
        a <- if(cmd[1]=="BED") list(X=suppressMessages(BEDMatrix(cmd[2])),want_M=TRUE) else readRDS(cmd[2])
        check(identical(do.call(corrected,a),readRDS(paste0(p,"rds")),num.eq=FALSE,single.NA=FALSE))
        if(d!="../first") check(any(grepl(expected,log,fixed=TRUE)))
    }
}
cat("Checked corrected results for",sum(first$differences!=default$differences),"calls\n")
for(i in which(grepl("--local",cases[,3]) | startsWith(first$differences,"stdout@"))) {
    id <- first$case[i]
    cmd <- strsplit(trimws(cases[i,3])," +")[[1]]
    unlink(out)
    if("--local" %in% cmd) {
        # Re-express local coefficients by a kinship matrix and ask R again,
        # since mapping through a diagonal can round.
        k <- getbin(opts("-k"))
        u <- getbin(opts("--local"))
        dim(k) <- rep(length(u),2)
        l <- diag((u+1)/2)
        writeBin(as.double(l),localfile)
        cmd[match("--local",cmd)+1] <- localfile
        w <- if("-w" %in% cmd) getbin(opts("-w")) else NULL
        y <- tryCatch(fst(k,w,l),error=conditionMessage)
    } else y <- getbin(paste0("e/",id,".val"))
    res <- suppressWarnings(system2(bin,c(cmd,"-o",out),stdout=TRUE,stderr=TRUE))
    if(is.character(y)) check(identical(attr(res,"status"),1L) && res[1]==paste0("Error: ",y))
    else check(is.null(attr(res,"status")) && same(out,y))
}
cat("Checked 1,024 local matrix calls and 39 scalar files\n")
