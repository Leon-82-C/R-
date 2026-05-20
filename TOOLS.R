library('MAGeCKFlute')
library("ggplot2")
library("ggpubr")
library('ggrepel')
library('reshape2')
library(dplyr)
library('clusterProfiler')
library(ggvenn)
#library(ggVennDiagram)
library(gridExtra)
library(enrichplot)
library(eulerr)
library(stringr)
library(readr)
library("dplyr")
library("rvest")
library("stringr")
library(httr)
library(jsonlite)
library(xml2)
library(openxlsx)

ID <- data.frame(ID_list)
write.csv(ID,'id.csv',col.names = FALSE)

ID_list<-character()


gdata1<-read.csv('gdata1.csv')
write.csv(gdata2,'gdata4.csv',row.names = FALSE)
gdata$EntrezID = ID_list

for (i in 1:nrow(gdata)) {
  if(length(gdata[i,1])!=0){
    # species = gsub(" ","%20", gene.table[i,4])
    species = "Green%20Monkey"
    IMUFE_url<-paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gene&term=",gdata[i,1],"+AND+",species,"&sort=Relevance&retmode=xml&RetMax=1")
    r<-RETRY("GET",IMUFE_url)
    allSourceCode<-content(r)  
    allSourceCode <- allSourceCode %>%
      html_node("Id")
    IMUFE_text <- allSourceCode %>%
      html_text()
    ID<-IMUFE_text
    print(paste(i,gdata[i,1],ID))
    ID_list[i]<-ID
    stop_for_status(r)
  }
  # break
}




























  