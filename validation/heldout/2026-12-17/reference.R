options(readr.num_threads=1)
library(popkin)
library(BEDMatrix)
stopifnot(getRversion()=="4.3.3", packageVersion("popkin")=="1.3.23",
          grepl("/blas/libblas",extSoftVersion()[["BLAS"]]))
set.seed(619437)
args <- commandArgs(TRUE)
dir.create(args[1])
setwd(args[1])
dir.create("i")
dir.create("e")
data(hgdp_subset)
bin <- function(x,file) writeBin(as.double(x), file, endian="little")
one <- function(x) sample(x,1)
pack <- function(X,p) {
    n <- ncol(X)
    m <- nrow(X)
    codes <- matrix(c(3,2,0,1)[match(X,c(0,1,2,NA))],m)
    v <- cbind(codes,matrix(0,m,(-n)%%4))
    bytes <- c(1,4,16,64) %*% matrix(t(v),4)
    writeBin(as.raw(c(108,27,1,bytes)),paste0(p,".bed"))
    ids <- paste0("x",sample.int(n))
    if(j%%23==1) ids[2] <- ids[1]
    writeLines(paste("f",ids,0,0,0,-9,sep="\t"),paste0(p,".fam"))
    writeLines(paste(7, paste0("v",seq_len(m)),0,seq_len(m), "T","C",sep="\t"),paste0(p,".bim"))
}
count <- 0
call <- function(cmd,expr,kind="file") {
    count <<- count+1
    base <- sprintf("e/%05d",count)
    f <<- function(s) paste0(base,".",s)
    cat(base,kind,cmd,sep="\t",file="calls.tsv",append=TRUE)
    cat("\n",file="calls.tsv",append=TRUE)
    notices <- character()
    status <- tryCatch(withCallingHandlers({
        val <- force(expr)
        if(kind=="file" || kind=="number") bin(val,f("val"))
        if(kind=="labels") {
            bin(val,f("val"))
            writeLines(colnames(val),f("labels"))
        }
        if(kind=="R") saveRDS(val,f("rds"),version=2,compress=FALSE)
        0L
    },warning=function(w){
        notices <<- c(notices,conditionMessage(w))
        invokeRestart("muffleWarning")
    }),error=function(e){
        writeLines(conditionMessage(e),f("err"))
        1L
    })
    writeLines(c(as.character(status),notices),f("exit"))
}
for(j in seq_len(as.integer(args[2]))) {
    p <- sprintf("i/d%03d",j)
    n <- one(c(3:17,21,31:33,47,63:65,86,127))
    m <- one(c(3,11,29,57,96,129,257,499,999:1002,2011))
    X <- matrix(sample(c(0:2,NA_integer_),m*n,TRUE,c(.39,.42,.19,one(c(0,0,.04,.3)))),m)
    if(j<=2) {
        S <- BEDMatrix(paste0("../sim",j))
        X <- t(as.matrix(S))
        n <- ncol(X)
    }
    if(j==3 || j%%41==0) {
        X <- hgdp_subset[sample.int(nrow(hgdp_subset),min(nrow(hgdp_subset),437)),sample.int(ncol(hgdp_subset),min(ncol(hgdp_subset),n)),drop=FALSE]
        n <- ncol(X)
        X[seq(1,nrow(X),by=3),] <- 2-X[seq(1,nrow(X),by=3),]
    }
    if(j==4) X[2,] <- NA
    if(j==5) X[] <- 2
    if(j==6) X <- rbind(rep(0,n),rep(1,n),rep(2,n))
    if(j==7) X[,2] <- NA
    if(j==8) X <- matrix(rep(c(2,0),length.out=n),1)
    if(j==9) X[1,] <- 1
    if(j==10) X[] <- NA
    if(j==11) X <- matrix(c(0,2,NA,NA,2,0,0,NA,2),3,3)
    n <- ncol(X)
    pack(X,p)
    B <- suppressMessages(BEDMatrix(p))
    stopifnot(all.equal(unname(t(as.matrix(B))),unname(X),check.attributes=FALSE)==TRUE)
    L <- sample(paste0("g",1:one(2:min(n,8))),n,TRUE)
    L[1:2] <- c("g2","g1")
    if(j==12) L[] <- "only"
    if(j==13) L <- L[-1]
    if(j==14) L <- c(L,"spare")
    if(j==15) L[2] <- "NA"
    labs <- paste0(p,".l")
    writeLines(L,labs)
    sub <- sample.int(n,max(2,n%/%2))
    if(j%%2==0) sub <- sort(sub)
    writeLines(as.character(sub-1),paste0(p,".sub"))
    main <- function(opts="",lab=FALSE,mor=FALSE,chunk=1000,sel=FALSE,input=p) {
        cmd <- paste("popkin -i",input,"-o OUT",opts,if(lab) paste("-l",labs),
                     if(mor) "--mean-of-ratios", if(chunk!=1000) paste("--m-chunk",chunk),
                     if(sel) paste("-s",paste0(p,".sub")))
        call(cmd,{
            b <- if(input==p) B else suppressMessages(BEDMatrix(input))
            l <- if(lab) L else NULL
            z <- popkin(b,l,want_M=TRUE,mean_of_ratios=mor,m_chunk_max=chunk)
            a <- popkin_A(b,mean_of_ratios=mor,m_chunk_max=chunk)
            ix <- if(sel) sub else seq_len(n)
            amin <- popkin_A_min_subpops(a$A[ix,ix,drop=FALSE],l)
            k <- if(sel) 1-a$A[ix,ix]/amin else z$kinship
            M <- z$M[ix,ix]
            fam <- read.table(paste0(p,".fam"),colClasses="character")[ix,1:2]
            names(fam) <- c("fam","id")
            G <- if(grepl("-c\\b",opts,perl=TRUE)) inbr_diag(k) else k
            if(grepl("-d",opts)) G <- 2*G
            genio::write_grm(sub("\\.grm.bin$","",f("grm.bin")),G,M,fam,verbose=FALSE)
            bin(amin,f("amin"))
            if(grepl("--f64",opts)) {
                bin(k,f("kinship.f64"))
                bin(M,f("M.f64"))
                bin(amin,f("A_min.f64"))
            }
            v <- rowMeans(X,na.rm=TRUE)
            writeLines(as.character(c(length(ix),nrow(X),sum(v==0|v==2,na.rm=TRUE),sum(is.na(v)))),f("counts"))
        },"grm")
    }
    if(j<=16) {
        main()
        main("-c")
        main("-d")
        main("--plain")
        main("-q")
        main("--overwrite")
        main("-t 2")
        main(lab=TRUE)
        main(mor=TRUE)
        main(chunk=5)
        main(sel=TRUE)
    }
    main("--f64")
    main(paste("--f64",one(c("-c","-d","-c -d","--plain","-t 2","-t 1","--overwrite",""))),TRUE)
    main("--f64",one(c(TRUE,FALSE)),TRUE,one(c(1,3,7,31,64,1000)))
    main("--f64 -t 1",sel=TRUE)
    if(j==16) {
        for(s in c(".fam",".bim")) file.copy(paste0(p,s),paste0("i/broken",s))
        raw <- readBin(paste0(p,".bed"),"raw",1e7)
        writeBin(raw[-length(raw)],"i/broken.bed")
        main("--f64",input="i/broken")
    }
    if(j<=80) {
        colnames(X) <- paste0("donor",seq_len(n))
        if(j%%7==0) colnames(X)[2] <- colnames(X)[1]
        if(j%%8==0) colnames(X) <- NULL
        ra <- list(X=X,subpops=if(j%%2==1) L else NULL,want_M=j%%3!=0,
                   mean_of_ratios=j%%4<2,m_chunk_max=one(c(7,29,1000)))
        if(j%%5==0) {ra$X <- t(X); ra$loci_on_cols <- TRUE}
        if(j==17) ra$n <- n+1
        if(j==18) ra$mem_factor <- 1.1
        if(j==19) ra$mem_lim <- -5
        if(j==20) ra$n <- n-1
        if(j==21) ra$X <- X[FALSE,,drop=FALSE]
        if(j==22) ra$mem_lim <- 0.0001
        saveRDS(ra,paste0(p,".rds"),version=2,compress=FALSE)
        call(paste("R",paste0(p,".rds")),do.call(popkin,ra),"R")
        if(j<=16) call(paste("BED",p),popkin(B,want_M=TRUE),"R")
    }
    K <- tryCatch(popkin(B),error=function(e) NULL)
    if(is.null(K)||any(!is.finite(K))) K <- diag(runif(n,.41,.89))
    if(j%%19==0) K[1,2] <- 0.81
    if(j%%29==0) K[2,1] <- K[1,2]+1e-12
    if(j%%31==0) diag(K)[1:2] <- c(1,0)
    if(j%%47==0) K[2,1] <- K[1,2] <- NA
    w <- runif(n)
    w <- w/sum(w)
    if(j%%32==0) w <- w[-1]
    if(j%%53==0) w[] <- 0
    local <- runif(n,-.15,.4)
    if(j%%33==0) local[2] <- 1
    S <- if(j%%13==0) rep("a",n) else paste0(L,sample(1:3,length(L),TRUE))
    bin(K,paste0(p,".k"))
    bin(w,paste0(p,".w"))
    bin(local,paste0(p,".loc"))
    writeLines(S,paste0(p,".s"))
    k <- paste("-k",paste0(p,".k"))
    lab <- paste("-l",labs)
    wt <- paste("-w",paste0(p,".w"))
    loc <- paste("--local",paste0(p,".loc"))
    call(paste("inbr",k,"-o OUT"),inbr(K))
    call(paste("inbr-diag",k,"-o OUT"),inbr_diag(K))
    call(paste("pwfst",k,"-o OUT"),pwfst(K))
    call(paste("fst",k),fst(K),"number")
    call(paste("fst",k,wt),fst(K,w),"number")
    call(paste("fst",k,lab),fst(K,weights_subpops(L)),"number")
    call(paste("fst",k,loc),fst(K,x_local=local),"number")
    call(paste("fst",k,wt,loc),fst(K,w,local),"number")
    call(paste("mean-kinship",k),mean_kinship(K),"number")
    call(paste("mean-kinship",k,wt),mean_kinship(K,w),"number")
    call(paste("a-min",k),popkin_A_min_subpops(K),"number")
    call(paste("a-min",k,lab),popkin_A_min_subpops(K,L),"number")
    call(paste("avg-kinship-subpops",k,lab,"-o OUT"),avg_kinship_subpops(K,L),"labels")
    call(paste("weights",lab,"-o OUT"),weights_subpops(L))
    call(paste("weights",lab,"--sublabs",paste0(p,".s"),"-o OUT"),weights_subpops(L,S))
    call(paste("rescale",k,lab,"-o OUT"),rescale_popkin(K,L))
    v <- one(c("1","0","0.03","-0.125","1e-307","0.9999999999999999"))
    call(paste("rescale",k,"--min-kinship",v,"-o OUT"),rescale_popkin(K,min_kinship=as.numeric(v)))
    if(j<=16) {
        call(paste("show",paste0(p,".w")),w,"number")
        call(paste("show",paste0(p,".k"),"--matrix"),t(K),"number")
    }
    if(j%%20==0) print(c(j,count))
}
