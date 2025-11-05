getwd()

library(dplyr)
library(stringr)
library(openxlsx)
library(data.table)
library(writexl)
library(readr)
library(ggplot2)
library(reshape2)
library(glue)

month <- 72
date <- format(Sys.Date(), "%y%m%d")
set.seed(20220902)

dir.create("chr8_50genes")
geno_file <- "chr8_t2d_long_600var_1029_geno.csv"   
patients_eid_pheno <- fread("251028_21102_patients_eid_pheno_final_72_long.csv")
dbnsfp_dir <- "./dbnsfp"
gnomad_dir <- "./gnomAD"
out_dir <- "./chr8_50genes"

genes <- read.xlsx("251031_chr8_659_gene_list_352_659.xlsx")

gene_list <- genes$gene 

ukb_raw_header <- colnames(read_csv(geno_file, n_max = 0, progress = FALSE))
ukb_raw_header_removed_tail <- str_remove(ukb_raw_header[1:length(ukb_raw_header)], "_.*$")

result_fin <- data.frame()


process_each_gene <- function(gene_symbol){
  message(glue("======{gene_symbol}======"))
  
  #### dbNSFP,gnomAD load -> variant_key
  dbnsfp_path <- file.path(dbnsfp_dir, glue("UKBB_dbNSFP_{gene_symbol}_5.0a.csv"))
  gnomad_path <- file.path(gnomad_dir, glue("UKBB_gnomAD_4.1v_{gene_symbol}.csv"))
  
  missing <- character()
  if (!file.exists(dbnsfp_path)) missing <- c(missing, sprintf("dbNSFP: %s", dbnsfp_path))
  if (!file.exists(gnomad_path)) missing <- c(missing, sprintf("gnomAD: %s", gnomad_path))
  
  if (length(missing) > 0) {
    warning(sprintf("[%s] 파일 없음. → %s. 스킵.",
                    gene_symbol, paste(missing, collapse = " | ")))
    return(NULL)
  }
  
  dbnsfp <- fread(dbnsfp_path)
  
  dbnsfp <- dbnsfp %>% mutate(dbSNP = str_replace_all(GRCh38_F,':','\\.'), DB='dbNSFP')
  dbnsfp_row <- union(grep('D',dbnsfp$SIFT_pred),grep('D',dbnsfp$Polyphen2_HVAR_pred))
  dbnsfp_target <- dbnsfp[dbnsfp_row,]
  
  dbnsfp_target <- dbnsfp_target %>% mutate(gnomAD4.1_joint_AF = as.numeric(gnomAD4.1_joint_AF))
  dbnsfp_target %>% filter(is.na(gnomAD4.1_joint_AF) | gnomAD4.1_joint_AF < 0.05) %>% nrow()
  dbnsfp_target %>% filter(!is.na(gnomAD4.1_joint_AF) & gnomAD4.1_joint_AF > 0.05) %>% nrow()
  dbnsfp <- dbnsfp_target %>% filter(is.na(gnomAD4.1_joint_AF) | gnomAD4.1_joint_AF < 0.05)
  
  colvar <- c("dbSNP","GeneSymbol","Ref","Alt","HGVS.c","HGVS.p","rm","DB")
  
  dbnsfp_simp <- dbnsfp %>% select(dbSNP, Genesymbol, ref, alt, HGVSc_snpEff, HGVSp_snpEff, rs_dbSNP, DB)
  colnames(dbnsfp_simp) <- colvar
  
  gnomad <- fread(gnomad_path)
  gnomad <- gnomad %>% mutate(dbSNP = str_replace_all(GRCh38_F,':','\\.'), DB='pLoF')
  
  gnomad_simp <- gnomad %>% select(dbSNP,Genesymbol,Reference,Alternate,Transcript_Consequence, Protein_Consequence,rsIDs,DB)
  colnames(gnomad_simp) <- colvar
  variant_simp <- rbind(dbnsfp_simp, gnomad_simp)
  
  rm(dbnsfp_row, dbnsfp_target, dbnsfp_simp, gnomad_simp)
  
  ukb_key <- rbind(dbnsfp[,c("GRCh38_F","DB")],gnomad[,c("GRCh38_F","DB")])
  ukb_key <- unique(ukb_key, by = "GRCh38_F")
  ukb_variant_idx <- which(ukb_raw_header_removed_tail %in% ukb_key$GRCh38_F)
  cols_select <- c(1, ukb_variant_idx)
  cols_select <- sort(unique(cols_select))
  
  ###### 유전자용 subset 만들기.
  
  ukb_geno <- fread(
    geno_file,
    select = cols_select)
  colnames(ukb_geno)[1] <- "eid"
  
  ukb_eid_geno <- ukb_geno[eid %in% patients_eid_pheno$eid]
  
  rm(ukb_variant_idx, ukb_key, cols_select)
  
  ######## subset modification
  # 1. col_name change
  ukb_eid_geno_cols <- colnames(ukb_eid_geno)
  ukb_eid_geno_cols <- str_remove(ukb_eid_geno_cols[2:length(ukb_eid_geno_cols)], "_.*$")
  ukb_eid_geno_cols <- str_replace_all(ukb_eid_geno_cols,':','\\.')
  
  ukb_eid_geno_cols <- c("eid", ukb_eid_geno_cols)
  colnames(ukb_eid_geno) <- ukb_eid_geno_cols
  
  rm(ukb_eid_geno_cols)
  
  ################### patients filtering &&  eid_pheno+geno 
  
  ukb_clin <- patients_eid_pheno
  nrow(ukb_clin)
  ukb_clin <- ukb_clin %>% filter(age_condition >= 30) 
  nrow(ukb_clin) 
  ukb_clin <- ukb_clin %>% filter(creatinine_umolL != 0) 
  nrow(ukb_clin)
  ukb_clin <- ukb_clin %>% filter(eGFR >= 40)
  print(paste0(nrow(ukb_clin), "_after_patient_filtering"))
  
  ### 이전 분석에서 사용한 임상표현형 데이터 사용.
  ### eid를 기준으로 현재 50개 유전자 변이 데이터를 담은 서브셋과 통합
  
  case_in <- c(variant_simp$dbSNP)
  case_out <- c()
  
  ukb_eid_geno_af_p_filter <- ukb_eid_geno[eid %in% ukb_clin$eid]
  ukb_eid_pheno_geno <- merge(ukb_clin, ukb_eid_geno_af_p_filter, by = "eid", all.x = TRUE)
  
  ukb_final <- ukb_eid_pheno_geno
  ukb_final <- ukb_final %>%
    mutate(across(19:ncol(ukb_final), ~ ifelse(. == 0, 2, ifelse(. == 2, 0, .))))
  
  ukb_final <- as.data.frame(ukb_final)
  
  ukb_final$case_in <- rowSums(ukb_final[which(colnames(ukb_final) %in% case_in)], na.rm = T)
  ukb_final$case_out <- rowSums(ukb_final[which(colnames(ukb_final) %in% case_out)], na.rm = T)
  ukb_final <- ukb_final %>% mutate(case_in = ifelse(case_in > 0, 1, 0)) %>% mutate(case_out = ifelse(case_in == 0 & case_out == 0, 1, 0))
  table(ukb_final$case_in, ukb_final$case_out)
  
  ukb_final <- ukb_final %>% mutate(!!gene_symbol := ifelse(case_in==1, 1, ifelse(case_out==1, 0, NA)))
  
  
  ######### 표 : Statistics
  
  data_case_all <- ukb_final %>% mutate(case = !! rlang::sym(gene_symbol)) %>% filter(!is.na(case))
  
  table(data_case_all$case)
  table(data_case_all$t2dm_meds)
  
  data_case <- data_case_all
  
  ##################### functions #####################
  
  meanSD <- function(data){
    meanD <- round(mean(data, na.rm = T), digits = 2)
    sdD <- round(sd(data, na.rm = T), digits = 2)
    res <- paste0(meanD, ' ± ', sdD)
    return(res)
  }
  
  table2Cont <- function(column){
    if(column != 'obst_t2dm'){
      tableData <- data_case[which(!data_case[,column]%in%c(0, Inf, NA,'NaN')),]
    }else{
      tableData <- data_case[which(!data_case[,column]%in%c(Inf, NA, 'NaN')),]
    }
    
    n0 <- sum(tableData$case == 0, na.rm = TRUE)
    n1 <- sum(tableData$case == 1, na.rm = TRUE)
    
    if (n0 < 2 || n1 < 2) {
      res <- c(
        column,
        if (n0 > 0) meanSD(tableData[tableData$case == 0, column]) else NA,
        if (n1 > 0) meanSD(tableData[tableData$case == 1, column]) else NA,
        NA,
        NA
      )
      print(res)
      return(res)
    }
    
    # case 전체
    test <- t.test(tableData[which(tableData$case == 0),column], tableData[which(tableData$case == 1),column])
    
    res <- c(column,
             meanSD(tableData[which(tableData$case == 0),column]), 
             meanSD(tableData[which(tableData$case == 1),column]), 
             paste0(round(test$estimate[1]-test$estimate[2], digits = 2), ' (', round(test$conf.int[1], digits = 1), ', ', round(test$conf.int[2], digits = 1), ')'),
             round(test$p.value, digits = 4)) 
    
    print(res)
  }
  
  
  table2Disc <- function(column){
    tableData <- data_case[which(!data_case[,column]%in%c(Inf, NA)),]
    
    n0 <- sum(tableData$case == 0, na.rm = TRUE)
    n1 <- sum(tableData$case == 1, na.rm = TRUE)
    
    if (n0 == 0 || n1 == 0) {
      res <- c(column, NA, NA, NA, NA)
      print(res)
      return(res)
    }
    
    # case 전체 
    res <- c(column,
             100*round(sum(tableData[which(tableData$case == 0),column] == 1) / nrow(tableData[which(tableData$case == 0),]), digits = 4), 
             100*round(sum(tableData[which(tableData$case == 1),column] == 1) / nrow(tableData[which(tableData$case == 1),]), digits = 4), 
             round((sum(tableData[which(tableData$case == 1),column] == 1) / nrow(tableData[which(tableData$case == 1),])/
                      (sum(tableData[which(tableData$case == 0),column] == 1) / nrow(tableData[which(tableData$case == 0),]))),digits = 4),
             round(chisq.test(tableData$case, tableData[,column])$p.value, digits = 4)) 
    print(res)
  }
  
  
  ########### 각 결과값 확인하기
  {# 환자 수
    n0 <- sum(data_case$case == 0, na.rm = TRUE)
    n1 <- sum(data_case$case == 1, na.rm = TRUE)
    
    result <- data.frame(gene_symbol, n0, n1, "", "")
    
    # table(data_case$case)
    # table(data_case$obst_t2dm>=month, data_case$case)
    # chisq.test(table(data_case$obst_t2dm>=month, data_case$case))
    
    #colnames(data_share)
    quantile(data_case[which(data_case$case == 1),]$obst_t2dm, c(0.5, 0.25, 0.75))
    quantile(data_case[which(data_case$case == 0),]$obst_t2dm, c(0.5, 0.25, 0.75))
    table(data_case$meds_metformin, data_case$case)
    
    result2 <- rbind(result, table2Disc('meds_insulin')) # categories
    
    result <- rbind(result, table2Cont('age_baseline')) # 코호트 진입 나이 #int
    result <- rbind(result, table2Cont('age_condition')) # 발병연령#int
    result <- rbind(result, table2Cont('obst_t2dm')) # 유병기간 #int
    result <- rbind(result, table2Disc('sex_M1_F0')) # Categories
    result <- rbind(result, table2Cont('BMI_kg/m2')) #int
    result <- rbind(result, table2Cont('eGFR')) # int
    result <- rbind(result, table2Cont('HbA1c_mmol.mol')) #int
    result <- rbind(result, table2Disc('meds_metformin')) # categories
    result <- rbind(result, table2Disc('meds_SU')) # categories
    result <- rbind(result, table2Disc('meds_insulin')) # categories
    
    
    getAnywhere(table2Disc)
    rownames(result) <- c('info','age_baseline','age_condition','obst_t2dm','Sex','BMI','eGFR','HbA1c','MTF','SU','Insulin')
    rownames(result2) <- c('info','Insulin')
    
    colnames(result) <- paste0('V',1:ncol(result))
    colnames(result2) <- paste0('V',1:ncol(result2))
    
    
  }
  table(data_case$case)
  
  out_xlsx <- file.path(out_dir, glue("Table_chr8_{gene_symbol}_72_251101_variant_YN_long.xlsx"))
  write.xlsx(result, out_xlsx, rowNames = FALSE)
  
  
  result_fin <<- rbind(result_fin, result2)
  
  message(glue("======{gene_symbol}_end======"))
  
  return(result_fin)
}

# genes2 <- genes[68:nrow(genes),]
# lapply(genes2, process_each_gene) ; cat("The_end\n")

lapply(gene_list, process_each_gene) ; cat("The_end\n")


fwrite(result_fin, paste0(date, "_chr8_352_419genes_just_insulin_variant_YN_72_long.csv"), row.names = FALSE)
