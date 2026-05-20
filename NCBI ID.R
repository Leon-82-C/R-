setwd("E://work/biopython/")
library("dplyr")
library("rvest")
library("stringr")
library(httr)
library(jsonlite)
library(xml2)
library(openxlsx)

my_api_key <- "1dc0fda5e16412fa9fe8dd265d51707ab409" 

# gene.table<-read.xlsx("自噬相关基因list.xlsx")
gene.table<-read.csv("人转录因子敲除文库.csv")
ID_list<-character()
# species_convert = data.frame(spe=C("Human","Mouse", "Rat", "Chinese Hamster", "Green Monkey","Pig","Dog","Goat","Zebrafish","Chicken"),
#                             org=c("Human","Mouse", "Rat", ""))

# 匹配基因ID
for (i in 1:nrow(gene.table)) {
  if(length(gene.table[i,1])!=0){
    # species = gsub(" ","%20", gene.table[i,4])
    species = "Human"
    # 在请求URL中添加 api_key 参数
    IMUFE_url<-paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gene&term=",gene.table[i,1],"+AND+",species,"&sort=Relevance&retmode=xml&RetMax=1","&api_key=",my_api_key)
    r<-RETRY("GET",IMUFE_url)
    allSourceCode<-content(r)
    allSourceCode <- allSourceCode %>%
      html_node("Id")
    IMUFE_text <- allSourceCode %>%
      html_text()
    ID<-IMUFE_text
    print(paste(i,gene.table[i,1],ID))
    ID_list[i]<-ID
    stop_for_status(r)
  }
  # break
}

gene.table$ncbi<-ID_list
write.csv(gene.table,"人转录因子敲除文库_ID.csv", row.names = FALSE)

gene.table$name<-""
gene.table$species<-""
# 复核基因名和种属
for(i in 1:nrow(gene.table)){
  if(!is.na(gene.table[i,]$ncbi)){
    IMUFE_url<-paste0("https://www.ncbi.nlm.nih.gov/gene/",gene.table[i,]$ncbi)
    r<-RETRY("GET",IMUFE_url,encode = "UTF-8")
    allSourceCode<-content(r)
    allSourceCode <- allSourceCode %>%
      html_node("div[id=maincontent]")
    
    allSourceCode <- allSourceCode %>%
      html_node("div[class=content]")
    
    allSourceCode <- allSourceCode %>%
      html_node("div[class=rprt-body]")
    
    allSourceCode <- allSourceCode %>%
      html_node("div[id=summaryDiv]")
    
    allSourceCode <- allSourceCode %>%
      html_node("dl[id=summaryDl]")
    IMUFE_text <- allSourceCode %>%
      html_text(trim = TRUE)
    summary<-str_split(IMUFE_text,"\\n\\s+")[[1]]
    {
      if(length(grep("Official Symbol",summary))!=0){
        gene.table[i,]$name<-summary[grep("Official Symbol",summary)+1]
      }
      else if(length(grep("Symbol",summary))!=0){
        gene.table[i,]$name<-summary[grep("Symbol",summary)+1]
      }
    }
    
    if(length(grep("Organism",summary))!=0){
      gene.table[i,]$species<-summary[grep("Organism",summary)+1]
    }
  }
  
  print(paste(i,gene.table[i,]$name))
}
gene.table<-write.csv(gene.table, "人转录因子敲除文库_id_RE.csv", row.names = FALSE)

