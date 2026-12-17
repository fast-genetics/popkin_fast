library(BEDMatrix)
args <- commandArgs(TRUE)
source(args[1])
calls <- read.delim("calls.tsv",header=FALSE,quote="",stringsAsFactors=FALSE)
for(j in which(calls$V2=="R")) {
    dest <- paste0(args[3],"/",basename(calls[j,1]))
    cmd <- strsplit(calls[j,3]," ")[[1]]
    a <- if(cmd[1]=="BED") list(X=suppressMessages(BEDMatrix(cmd[2])),want_M=TRUE) else readRDS(cmd[2])
    notices <- character()
    messages <- character()
    status <- tryCatch(withCallingHandlers({
        v <- do.call(popkin_fast,c(a,list(exact=args[4]=="exact",program=args[2])))
        saveRDS(v,paste0(dest,".rds"),version=2,compress=FALSE)
        0L
    },warning=function(w){
        notices <<- c(notices,conditionMessage(w))
        invokeRestart("muffleWarning")
    },message=function(m){
        messages <<- c(messages,conditionMessage(m))
        invokeRestart("muffleMessage")
    }),error=function(e){
        writeLines(conditionMessage(e),paste0(dest,".err"))
        1L
    })
    writeLines(c(as.character(status),notices),paste0(dest,".exit"))
    writeLines(messages,paste0(dest,".stderr"))
}
