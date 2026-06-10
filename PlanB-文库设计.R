args=commandArgs(T)
file_path = args[2]
species = args[1]
run_path = args[3]
term = args[4]
print(file_path)
print(species)

setwd(run_path)

filepath<-file_path
dir.create(filepath)
library(ggplot2)
library(ggimage)
library(magick)
library(ggpubr)
library(httr)
library(jsonlite)
library(xml2)
library(Biostrings)
library(reticulate)
library(stringr)
source("Get_dot_region.R")
source("Get_dot_region2.R")
source("Get_dot_region3.R")
source("GC_analysis.R")
source("Get_dot_plot.R")
source("Get_GC_image.R")
source("KO_region_check_new.R")
source("KO_region_image2_new.R")
source("dot_analysis.R")


#  --------------------------------------------------------------------
information <- read.table(paste0(filepath,"//","information.csv"),sep=",", header = TRUE)
Gene <- read.table(paste0(filepath,"//","all_seq.txt"))[1,1]
Gene2 <- read.table(paste0(filepath,"//","long_seq.txt"))[1,1]
start <- information$start
strand <- information$strand
t_CDS_start <- information$t_cds_start
t_CDS_end <- information$t_cds_end
transcript.name <- information$transcript

transcript_data <- read.table(paste0(filepath,"//","all_transcript.csv"),sep=",", header = TRUE)
all_ko.data <- read.table(paste0(filepath,"//","transcript.csv"),sep=",", header = TRUE)
ko.data <- all_ko.data[which(grepl("NM", all_ko.data$transcript)),]
if(nrow(ko.data)==0){
  ko.data <- all_ko.data
}
t_Exon_region <- transcript_data[which(transcript_data$transcript==transcript.name),]
t_Exon_region_sort <- t_Exon_region[order(t_Exon_region$start), ]

transcript.table <- ko.data[!duplicated(ko.data$transcript),]$transcript
transcript.count <- length(transcript.table)
mark_region <- data.frame()

{
  if (strand == "plus") {
    Gene_rev <- FALSE
  }
  else{
    Gene_rev <- TRUE
  }
}

t_Exon_CDS <-  ko.data[which(ko.data$transcript == transcript.name),]

ATG_Exon<-t_Exon_CDS[1,]$Exon
stop_Exon<-t_Exon_CDS[nrow(t_Exon_CDS),]$Exon
ko.data <-
  transform(ko.data, times = numeric(nrow(ko.data)), cds_times = numeric(nrow(ko.data)))

for (i in 1:nrow(ko.data)) {
  times <- 0
  cds_times <- 0
  for (j in 1:nrow(ko.data)) {
    if (max(ko.data[i, ]$start, ko.data[j, ]$start) <= min(ko.data[i, ]$end, ko.data[j, ]$end)) {
      times <- times + 1
      if (!is.na(ko.data[j, ]$CCDS) & nchar(ko.data[j, ]$CCDS)>0){
        cds_times <- cds_times + 1
      }

    }
  }
  ko.data$times[i] <- times
  ko.data$cds_times[i] <- cds_times
}

# Exon_CDS <- ko.data[!duplicated(ko.data$transcript),]
Exon_CDS <- ko.data[which(ko.data$transcript == transcript.name), ][1,]

KO_region <-ko.data[which(ko.data$transcript == transcript.name), ]

l <- 0
CDS_length <- KO_region$end - KO_region$start + 1
# 6条及以上全基因设计（* 1），5条前50%基因设计（*0.5）
CDS_length_30 <- floor(sum(CDS_length) * 1)
for (q in 1:length(CDS_length)) {
  l <- l + CDS_length[q]
  if (l > CDS_length_30) {
    break
  }
}
{
  if (Gene_rev) {
    {
      if (q == 1) {
        t_CDS_30 <- KO_region[q, ]$end -  CDS_length_30
      }
      else{
        t_CDS_30 <-
          KO_region[q, ]$end -  CDS_length_30 + sum(CDS_length[1:(q - 1)])
      }
    }

  }
  else{
    {
      if (q == 1) {
        t_CDS_30 <- KO_region[q, ]$start +  CDS_length_30
      }
      else{
        t_CDS_30 <-
          KO_region[q, ]$start +  CDS_length_30 - sum(CDS_length[1:(q - 1)])
      }
    }
  }
}
KO_region <- KO_region[1:q,]

{
  if (Gene_rev) {
    n <- which(Exon_CDS$end > t_CDS_30)
    Exon_CDS <- Exon_CDS[n,]
  }
  else{
    n <- which(Exon_CDS$start < t_CDS_30)
    Exon_CDS <- Exon_CDS[n,]
  }
}

Exon_CDS <- Exon_CDS[!duplicated(Exon_CDS$start), ]
Exon_length <- Exon_CDS$end - Exon_CDS$start + 1
Exon_CDS <- cbind(Exon_CDS, Exon_length)

region_del <- numeric()
for (i in 1:nrow(KO_region)) {
  if (Gene_rev) {
    if (KO_region[i,]$end == t_CDS_end) {
      region_del <- append(region_del, i)
    }
  }
  else{
    if (KO_region[i,]$start == t_CDS_start) {
      region_del <- append(region_del, i)
    }
  }
}
if (length(region_del) != 0) {
  KO_region <- KO_region[-region_del,]
}

Exon_length <- KO_region$end-KO_region$start+1
KO_region <- cbind(KO_region, Exon_length)
print(KO_region)
{
  if (Gene_rev) {
    KO_region <- KO_region[order(-KO_region$times, -KO_region$end),]
  }
  else{
    KO_region <- KO_region[order(-KO_region$times, KO_region$end),]
  }
}

#times-1
if(nrow(Exon_CDS)!=0) {
  if (nrow(KO_region) != 0) {
    for (i in 1:nrow(KO_region)) {
      for (j in 1:nrow(Exon_CDS)) {
        if (Exon_CDS[j, ]$start >= KO_region[i, ]$start &
            Exon_CDS[j, ]$end <= KO_region[i, ]$end) {
          KO_region[i, ]$times <- KO_region[i, ]$times - 1
        }
      }
    }
  }
}

if(nrow(Exon_CDS)!=0){
  del<-numeric()
  for(i in 1:nrow(Exon_CDS)){
    times<-0
    for(j in 1:nrow(t_Exon_CDS)){
      if(Exon_CDS[i,]$start %in% c(t_Exon_CDS[j,]$start:t_Exon_CDS[j,]$end)){
        if(Exon_CDS[i,]$end>t_Exon_CDS[j,]$end){
          Exon_CDS[i,]$end<-t_Exon_CDS[j,]$end
        }
      }
      else if(Exon_CDS[i,]$end %in% c(t_Exon_CDS[j,]$start:t_Exon_CDS[j,]$end)){
        if(Exon_CDS[i,]$start<t_Exon_CDS[j,]$start){
          Exon_CDS[i,]$start<-t_Exon_CDS[j,]$start
        }
      }
      else{
        times<-times+1
      }
    }
    if(times==nrow(t_Exon_CDS)){
      del<-append(del,i)
    }
  }
  if(length(del)!=0){
    Exon_CDS<-Exon_CDS[-del,]
  }
}

Exon_CDS$Exon_length <- Exon_CDS$end - Exon_CDS$start + 1
KO_region <- rbind(KO_region, Exon_CDS)
KO_region <- KO_region[which(KO_region$Exon_length>=60),]

KO_region<-KO_region[!(duplicated(KO_region$Exon_length)&duplicated(KO_region$start)),]

{
  if (Gene_rev) {
    KO_region <- KO_region[order(-KO_region$cds_times,-KO_region$times,-KO_region$end),]
  }
  else{
    KO_region <- KO_region[order(-KO_region$cds_times,-KO_region$times, KO_region$end),]
  }
}

if(nrow(KO_region)!=0){
  if(Gene_rev){
    KO_region<-KO_region[which(KO_region$end<=t_CDS_end),]
  }
  else{
    KO_region<-KO_region[which(KO_region$start>=t_CDS_start),]
  }
}


if(nrow(KO_region)==0){
  write.table("4",paste0(filepath,"//","result2.txt"),row.names = FALSE,col.names = FALSE)
}

if(nrow(KO_region)!=0) {
  GC_del <- numeric()
  for (i in 1:nrow(KO_region)) {
    analysis_GC <- GC_analysis1(KO_region[i,])
    if (analysis_GC == TRUE) {
      GC_del <- append(GC_del, i)
    }
  }
  if (length(GC_del) != 0) {
    KO_region <- KO_region[-GC_del, ]
  }
  if(nrow(KO_region)==0){
    write.table("2",paste0(filepath,"//","result2.txt"),row.names = FALSE,col.names = FALSE)
  }
}

if(nrow(KO_region)!=0) {
  dot_del <- numeric()
  for (i in 1:nrow(KO_region)) {
    analysis_dot1 <- Get_dot_region1(KO_region[i,])
    analysis_dot2 <- Get_dot_region2(KO_region[i,])
    analysis_dot4 <- Get_dot_region4(KO_region[i,])
    if (analysis_dot1 == TRUE | analysis_dot2 == TRUE |
        analysis_dot4 == TRUE ) {
      dot_del <- append(dot_del, i)
    }
  }
  if (length(dot_del) != 0) {
    KO_region <- KO_region[-dot_del,]
  }
  if(nrow(KO_region)==0){
    write.table("2",paste0(filepath,"//","result2.txt"),row.names = FALSE,col.names = FALSE)
  }
}

print(KO_region)

gRNA<-data.frame(strand=character(),gRNA_seq=character(),analysis_seq=character(),Score1=numeric(),cctop=numeric(),start=numeric(),end=numeric())
if(nrow(KO_region)!=0){
  for(t in 1:nrow(KO_region)){
    ko_seq3<-substring(Gene,KO_region[t,]$start,KO_region[t,]$end)

    # if (Gene_rev) {
    #   seq <- DNAString(ko_seq3)
    #   seq_rev <- reverse(seq)
    #   ko_seq3 <- as.character(seq_rev)
    # }

    if(nchar(ko_seq3)>1500){
      ko_seq3<-substring(ko_seq3, 1, 1500)
    }
    # print(ko_seq3)
    source_python("crispor_table_download.py")
    py$run(ko_seq3,species,filepath,"2")

    gRNA.table <- read.csv(paste0(filepath,"//gRNA2.csv"), header = TRUE, encoding = "UTF-8")
    # print(gRNA.table)
    if (nrow(gRNA.table)==0) {
      next
    }
    #特异性得分60以下或CCTop小于56
    gRNA.del <- numeric()
    for (i in 1:nrow(gRNA.table)) {
      if (as.numeric(gRNA.table[i, 3]) < 60 | as.numeric(gRNA.table[i, 6]) < 56) {
        gRNA.del <- append(gRNA.del, i)
      }
    }
    if(length(gRNA.del)!=0){
      gRNA.table <- gRNA.table[-gRNA.del,]
    }
    #筛选不到gRNA时要及时退出
    if (nrow(gRNA.table)==0) {
      next
    }
    #获取每个gRNA在基因上的位置
    strand <- sub("[^a-zA-Z]+", "", gRNA.table[, 1])
    gRNA_seq <- substring(gRNA.table[, 2], 1, 20)
    Score1 <- gRNA.table[, 3]
    cctop <- gRNA.table[, 6]
    analysis_seq <-gsub(" ", "", substring(gRNA.table[, 2], 1, 24))
    gRNA.table <- cbind(strand, gRNA_seq, analysis_seq, Score1, cctop)
    gRNA.table <- as.data.frame(gRNA.table)
    gene <- DNAString(Gene)
    for (i in 1:length(gRNA.table[, 1])) {
      if (gRNA.table[i, ]$strand == "rev") {
        gRNA_rev <- DNAString(gRNA.table[i, ]$analysis_seq)
        gRNA_rev <- reverseComplement(gRNA_rev)
        rev <- matchPattern(pattern = gRNA_rev, subject = gene)
        rev_end <- end(rev)
        rev_start <- start(rev)
        rev_end <- end(rev)
        if(length(rev)>1){
          rev_start <- 0
          rev_end <- 0
        }
        gRNA.table[i, 6] <- rev_start
        gRNA.table[i, 7] <- rev_end
      }
      else if (gRNA.table[i, ]$strand == "fw") {
        fw <-
          matchPattern(pattern = gRNA.table[i, ]$analysis_seq,
                       subject = gene)
        fw_start <- start(fw)
        fw_end <- end(fw)
        if(length(fw)>1){
          fw_start <- 0
          fw_end <- 0
        }
        gRNA.table[i, 6] <- fw_start
        gRNA.table[i, 7] <- fw_end
      }
    }
    names(gRNA.table)[6:7] <- c("start", "end")

    gRNA.table<-gRNA.table[which(gRNA.table$start != 0), ]
    if (nrow(gRNA.table)==0) {
      next
    }

    #局部GC含量大于80%或小于25%，避免该区域
    GC_avoid_region <- GC_analysis2(KO_region[t, ])

    if (nrow(GC_avoid_region) != 0) {
      GC_del <- numeric()
      for (i in 1:nrow(gRNA.table)) {
        for (j in 1:nrow(GC_avoid_region)) {
          if (gRNA.table[i, ]$start %in% c(GC_avoid_region[j, 1]:GC_avoid_region[j, 2]) |
              gRNA.table[i, ]$end %in% c(GC_avoid_region[j, 1]:GC_avoid_region[j, 2])) {
            GC_del <- append(GC_del, i)
          }
        }
      }
      if (length(GC_del) != 0) {
        gRNA.table <- gRNA.table[-GC_del,]
      }
    }

    if(Gene_rev){
      gRNA.table<-gRNA.table[which(gRNA.table$start>t_CDS_30),]
    }
    else{
      gRNA.table<-gRNA.table[which(gRNA.table$end<t_CDS_30),]
    }

    if (nrow(gRNA.table)==0) {
      next
    }


    #切割得分大于65的优先
    gRNA.table<-rbind(gRNA.table[which(gRNA.table$cctop>=65),],gRNA.table[which(gRNA.table$cctop<65),])

    #删除重叠大于4bp的gRNA序列
    w<-1
    repeat{
      s<-which(abs(gRNA.table$end - gRNA.table[w,]$end) <= 20 & abs(gRNA.table$end - gRNA.table[w,]$end)!=0)
      if(length(s)!=0){
        gRNA.table<-gRNA.table[-s,]
      }
      w<-w+1
      if(w >= nrow(gRNA.table)){
        break
      }
    }

    #排除完全重叠的情况
    gRNA.table<-gRNA.table[!duplicated(gRNA.table$end),]
    gRNA.table<-rbind(gRNA.table[which(gRNA.table$Score1>=70),],gRNA.table[which(gRNA.table$Score1<70),])
    {

      n <- nrow(gRNA)
      m <- nrow(gRNA.table)
      if (n + m > 6) {
        m <- 6 - n
      }
      gRNA.table<-gRNA.table[which(!(gRNA.table$analysis_seq %in% gRNA$analysis_seq)),]
      gRNA[(n+1):(n + m), ] <- gRNA.table[1:m, ]
      # gRNA<-gRNA[!duplicated(gRNA$analysis_seq),]

      n <- nrow(gRNA)
      if (n == 6) {
        break
      }

    }
  }
}

if (nrow(gRNA) == 0) {
  print("fail")
  write.table("3",paste0(filepath,"//","result2.txt"),row.names = FALSE,col.names = FALSE)
}
# 输出 ----------------------------------------------------------------------
if (nrow(gRNA) != 0) {
  print(gRNA)
  output <- data.frame(Gene=character(),gRNA1=character(),gRNA2=character(),gRNA3=character(),gRNA4=character(),
                       gRNA5=character(),gRNA6=character(),gRNA7=character(),gRNA8=character(),gRNA9=character(),
                       gRNA10=character(),gRNA11=character(),gRNA12=character(),gRNA13=character(),gRNA14=character(),
                       gRNA15=character(),gRNA16=character(),gRNA17=character(),gRNA18=character(),gRNA19=character())
  output[1, 1] <- term
  for(i in 1:nrow(gRNA)){
    output[1,i+1] <- gRNA[i,]$analysis_seq
  }
  write.csv(output, file = paste0(filepath,"//","planB.csv"), row.names = FALSE)
  print("success")
}