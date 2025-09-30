library(ape)
library(poppr)
args = commandArgs(trailingOnly=TRUE)
infile<-args[1]
dataset<-gsub("_jointcalls.vcf.*", "", infile)

pangenome <- read.dna(infile, format = "fasta")
x <- DNAbin2genind(pangenome)
pgpist <- as.genclone(x)
x.dist <- poppr::bitwise.dist(pgpist,percent=FALSE)
write.table(as.matrix(x.dist),file=paste0(infile,".table"),sep="\t",quote=F,row.names=T)
mlg.filter(pgpist, algorithm="nearest_neighbor", distance = bitwise.dist, percent = FALSE) <- 16
idlist<-mlg.id(pgpist)
idlist
mlglist<-data.frame("MLG","strain")
colnames(mlglist) <- c("V1","V2")
for (name in names(idlist)) {
            newframe<-as.data.frame(cbind(paste0(dataset,"_",name),idlist[[name]]))
                mlglist<-rbind(mlglist,newframe)
}
colnames(mlglist)<-c("MLG","strain")
mlglist<-mlglist[mlglist$strain != "strain",]
write.table(mlglist,file=paste0(infile,".MLG15"),sep="\t",quote=F,row.names=F)
mlglist
