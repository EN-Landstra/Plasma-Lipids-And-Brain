#Functions general brain outcomes 

#### Cleaning data#### 

#Scaling 
scale2 <- function(x, na.rm = TRUE) (x - mean(x, na.rm = na.rm)) / sd(x, na.rm)

#Negating the %in% function 

`%notin%` = Negate(`%in%`)

#Function to calculate the number of nas 

calculate_nas <- function(data) { 
  nas <- data %>% 
    dplyr::select(everything()) %>% 
    summarise_all(funs(sum(is.na(.)))) %>% 
    as.numeric()
}

#Selecting certain lipids (non-duplicates) 

select_lipids <- function(data) {  
  
  logical <- data.frame(singles = NA,
                        doubles = NA, 
                        totals = NA, 
                        all = NA)
  counter = 1 
  
  for (c in colnames(data)) { 
    
    #The lipids that have duplicates, so only FA should be selected 
    s <- ifelse(grepl("CER_FA", c) | grepl("SM_FA", c) | grepl("CE_FA", c) | grepl("MAG_FA", c) | grepl("LPE_FA", c) | grepl("LPC_FA",c),  TRUE, FALSE) 
    
    #The lipids were FA and non-FA should be selected, as well as TAGn and TAG_ 
    d <- ifelse(grepl("_TAG", c) | grepl("_DAG_", c) | grepl("_PC_", c) | grepl("_PE_", c) | grepl("_PI_", c) | grepl("TOTAL_", c),
                TRUE, FALSE)
    
    #The total concentrations  
    t <- ifelse(grepl("TOTAL", c) | c == "BIO_MTB_LIPID_DAG_R1" | c == "BIO_MTB_LIPID_DAG_MP_R1" | c == "BIO_MTB_LIPID_TAG_R1" | c == "BIO_MTB_LIPID_TAG_MP_R1" | c == "BIO_MTB_LIPID_CE_R1" | c == "BIO_MTB_LIPID_CE_MP_R1" | c == "BIO_MTB_LIPID_MAG_R1" | c == "BIO_MTB_LIPID_MAG_MP_R1", 
                TRUE, ifelse(c == "BIO_MTB_LIPID_PC_R1" | c == "BIO_MTB_LIPID_PC_MP_R1" | c == "BIO_MTB_LIPID_PE_R1" | c == "BIO_MTB_LIPID_PE_MP_R1" | c == "BIO_MTB_LIPID_PI_R1" | c == "BIO_MTB_LIPID_PI_MP_R1" | c == "BIO_MTB_LIPID_LPE_R1" | c == "BIO_MTB_LIPID_LPE_MP_R1" | c == "BIO_MTB_LIPID_LPC_R1" | c == "BIO_MTB_LIPID_LPC_MP_R1", 
                             TRUE,  ifelse(c == "BIO_MTB_LIPID_CER_R1" | c == "BIO_MTB_LIPID_CER_MP_R1" | c == "BIO_MTB_LIPID_DCER_R1" | c == "BIO_MTB_LIPID_DCER_MP_R1" | c == "BIO_MTB_LIPID_HCER_R1" | c == "BIO_MTB_LIPID_HCER_MP_R1" | c == "BIO_MTB_LIPID_LCER_R1" | c == "BIO_MTB_LIPID_LCER_MP_R1" | c == "BIO_MTB_LIPID_SM_R1" | c == "BIO_MTB_LIPID_SM_MP_R1",
                                           TRUE, FALSE))) 
    
    #A vector combining all conditions 
    a <- ifelse(s == T | d == T | t == T, T, F)
    
    logical[counter,] <- data.frame(singles = s, 
                                    doubles = d,
                                    totals = t, 
                                    all = a)
    counter = counter + 1 
  }
  
  logical
  
}


# Detecting outliers 

outliers <- function(x, na.rm = FALSE) { 
  #Getting the mean and SD 
  mean <- as.numeric(mean(x, na.rm = TRUE)) 
  sd <- as.numeric(sd(x, na.rm = TRUE))
  
  #Calculating the threshold on the basis of 3SDs 
  lower <- mean - 3*sd 
  upper <- mean + 3*sd 
  
  #return logical vector 
  
  x > upper | x < lower 
  
}

remove_outliers <- function(df, cols = names(df)) { 
  for (col in cols) {
    df <- df[!outliers(df[[col]]),]
  }
  df
}



####Preparing dataset ####


total.carb <- function(data) { 
  as.numeric(ifelse(data$class == "TAG", paste(data$TAG_carb), ifelse(!is.na(data$carb2), paste(data$carb1 + data$carb2), paste(data$carb1))))
}

total.bond <- function(data) { 
  as.numeric(ifelse(data$class == "TAG", paste(data$TAG_bond), ifelse(!is.na(data$bond2), paste(data$bond1 + data$bond2), paste(data$bond1))))
}

#mono/saturated/polyunsaturated 

smp_function <- function(data) { 
  ifelse(data$total_bonds == 0, paste("SFA"), ifelse(data$total_bonds == 1, paste("MUFA"), paste("PUFA")))}


#Preparing the lipid variables / extracting the useful information 

#See what you got 

#lipidclass <- linear_Volum_tot$lipidclass

#head(lipidclass)

#for (ii in seq(1,14)){
#  print(ii)
#  print(unique(sapply(strsplit(lipidclass, "_"), function(x){x[ii]})))
#}


# Solution



prep_data <- function(lipidclass){
  
  ## creating output data frame
  # columns: class, raw, FA, R1, MP, TAG1, TAG2, Rest of numbers (4 max)
  output <- as.data.frame(matrix(data=NA,nrow=length(lipidclass),ncol=11))
  colnames(output) <- c("class", "raw", "FA", "R1", "MP", "TAG_carb", "TAG_bond", "carb1", "bond1", "carb2", "bond2")
  output$FA <- FALSE
  output$R1 <- FALSE
  output$MP <- FALSE
  count<-0
  
  # start string manipulation for each entry
  for (each in lipidclass){
    count<- count+1
    
    # do initial split
    element_list <- unlist(strsplit(each, '_'))[-(1:3)]
    
    ## finish clean up
    fix_needed<- c('FA', 'TAG')
    
    # correct FA and TAG (extracting numbers)
    for (ii in seq(1, length(fix_needed))){
      idx <- grepl(paste(fix_needed[ii],'[0-9]', sep=''),element_list)
      element_list[idx] <- sub("(*.)(\\d)", '\\1_\\2', element_list[idx])
    }
    
    # collapse and update split
    element_list <- unlist(strsplit(paste(element_list, collapse='_'),'_'))
    
    # start populating output with boolean answers
    output[count,]$class<-element_list[1]
    if (output[count,]$class=='PE'){
      if (element_list[2] %in% c('P','O')){
        output[count,]$class<-paste(element_list[1],element_list[2],sep="_")
      }
    }
    output[count,]$raw<-each
    if ('FA' %in% element_list){
      output[count,]$FA <- TRUE
    }
    if ('R1' %in% element_list){
      output[count,]$R1 <- TRUE
    }  
    if ('MP' %in% element_list){
      output[count,]$MP <- TRUE
    }
    
    # special treatment to account for TAG with numbers
    number_idx <- which(!is.na(as.numeric(element_list)))
    if (output[count,]$class=='TAG'){
      # check if second entry is numeric
      if (!is.na(as.numeric(element_list[2]))){
        output[count,]$TAG_carb <- as.numeric(element_list[2])
        output[count,]$TAG_bond <- as.numeric(element_list[3])
        number_idx <- number_idx[-c(1,2)]
      }
    }
    
    # fill in rest of numbers
    col_count<-which(colnames(output)=='carb1')
    for (num in number_idx){
      output[count,col_count] <- as.numeric(element_list[num])
      col_count<-col_count + 1
    }
    output$FA[output$class == "TAG" & !is.na(output$TAG_carb)] <- FALSE
    
    
  }
  
  output
  
}


#Calculating enrichment 

#The function for calculating enrichment is (k/m)/(n-k)/(N-m)
#Where k= the number of significant metabolites in the group, 
#m is the total number of metabolites in the group that are detected, 
#n is the total number of signficiant metabolites in the whole dataset  
#N is the total number of detected metabolites in the whole dataset. 

enrichment_x <- function(data, names) { #names should be SMP or classes and specifies what variables the enrichment is run on 
  data_frame <- data.frame(Outcome = NA, Class = NA,  k = NA, m = NA, n = NA, N_total = NA, MP = NA, enrich = NA ) 
  
  counter = 1 
  
  if (names == "classes") { 
  for (b in Mol) { 
    
    #filtering the data for the correct mol value 
    sub <- data %>% 
      filter(MP == b) %>% 
      filter(!is.na(total_carb))  #Excludes the totals 
    
    #Calculates the total number of metabolites in the set, excluding the totals 
    N_total <- nrow(sub) 
    
    #Making it numeric 
    sub$padj <- as.numeric(sub$padj)
 
    #Gets only the significant metabolites 
    sub2 <- sub %>% 
      filter(padj <0.05) 
    
    n <- nrow(sub2)
    
    for(i in lipid_classes) {       #Now getting the specifics per lipid class 
      subset <- data %>% 
        filter(class == i) %>% 
        filter(MP == b) %>% 
        filter(!is.na(total_carb))
      
      #number of metabolites in the respective lipid class 
      m <- nrow(subset)
      
      subset$padj <- as.numeric(subset$padj)
      
      subset2 <- subset %>% 
        filter(padj < 0.05) 
      
      #Number of significant associations in the lipid class 
      k <- nrow(subset2)
      
      #Calculating the enriccmnet using the number of significant associations in the lipid class, the total number of metabolites in the lipid class 
      #And the total number of significant associations overall (and the nonsignificant)
      #So creates a ratio of the observed over the expected proportion of the significant associations. 
      enrich <- (k/m)/((n-k)/(N_total-m))
      
      #saving the data 
      data_frame[counter,] <- rbind(Outcome = paste(unique(data$Outcome)), 
                                    Class = i, 
                                    k = k, 
                                    m = m, 
                                    n = n, 
                                    N_total = N_total, 
                                    MP = b, 
                                    enrich = enrich)
      counter = counter +1 
    }
  } } 
  
if (names == "SMP") { 
  for (b in Mol) { 
    
    sub <- data %>% 
      filter(MP == b) %>% 
      filter(!is.na(total_carb)) 
    
    N_total <- nrow(sub) 
    
    sub$padj <- as.numeric(sub$padj)
    
    sub2 <- sub %>% 
      filter(padj <0.05) 
    
    n <- nrow(sub2)
    
    for(i in lipid_classes) { 
      subset <- data %>% 
        filter(SMP == i) %>% 
        filter(MP == b) %>% 
        filter(!is.na(total_carb))
      
      m <- nrow(subset)
      
      subset$padj <- as.numeric(subset$padj)
      
      subset2 <- subset %>% 
        filter(padj < 0.05) 
      
      k <- nrow(subset2)
      
      enrich <- (k/m)/((n-k)/(N_total-m))
      
      
      data_frame[counter,] <- rbind(Outcome = paste(unique(data$Outcome)), 
                                    Class = i, 
                                    k = k, 
                                    m = m, 
                                    n = n, 
                                    N_total = N_total, 
                                    MP = b, 
                                    enrich = enrich)
      counter = counter +1 
    }
  }
}
  data_frame 
}



#### Linear models ####

library(poolr)

linear_models <- function(data, method, lipids, DV, covars) { 
  
  # MAking the dataframe 
  lin2 <- data.frame(Outcome = NA, 
                     lipidclass = NA,  
                     Pvalue = NA, 
                     Estimate = NA, 
                     Upper = NA, 
                     Lower = NA, 
                     Nrow = NA, 
                     estimate_f= NA, 
                     p_f = NA, 
                     estimate_m = NA, 
                     p_m = NA, 
                     p_inter=NA, 
                     adj_r = NA, 
                     f_stat = NA, 
                     age_inter = NA, 
                     p_age = NA,
                     padj = NA, 
                     padj_m = NA, 
                     padj_f = NA, 
                     p_nyholt = NA, 
                     model = NA)
  
  counter = 1 #This allows us to move the row one up later in the formula, so it doesn't overwrite data
    
    for (a in DV) {
      
      
      for(b in names(lipids)) {
        
        factor <- paste(b, "BASE_SEX_R1", sep="*")
        
        if(sum(!is.na(data[[b]][complete.cases(data[[a]])]) ==TRUE) > 0.10*nrow(data)) { #This compares all individual values of b to all individual values of a that are both non na (complete case or not na). It selects the variable if the sum of them is larger than 30.
          
          fit <- lm(formula=paste(a,"~", factor , "+", covars, sep=""), 
                    data=data, 
                    na.action=na.exclude)
          
          #Covars with sex 
          covars2 <- paste(covars, "+ BASE_SEX_R1")
          fit_nor <- lm(formula=paste(a, "~", b, "+", covars2), 
                        data=data, 
                        na.action=na.exclude)
          
          
          fit_fem <- lm(formula=paste(a, "~", b, "+", covars), 
                        data=data[data$BASE_SEX_R1 == "f",], 
                        na.action=na.exclude)
          
          fit_man <- lm(formula=paste(a, "~", b, "+", covars),
                        data=data[data$BASE_SEX_R1 == "m",], 
                        na.action=na.exclude) 
          
          nro <- fit$model %>% nrow() #On how many participants is it based
          
          sum_int <- summary(fit)
          sum_nor <- summary(fit_nor)
          sum_fem <- summary(fit_fem)
          sum_man <- summary(fit_man)
          
          n <- nrow(sum_int$coefficients)
          
          coef <- sum_nor$coefficients[2,1]
          coef2 <- ifelse(sum_int$coefficients[n,4] <0.05, 
                          sum_fem$coefficients[2,1],
                          NA)
          coef3 <- ifelse(sum_int$coefficients[n,4] <0.05, 
                          sum_man$coefficients[2,1], 
                          NA) 
          
          p_in <- sum_int$coefficients[n,4]
          
          p <- sum_nor$coefficients[2,4]
          p2 <- ifelse(sum_int$coefficients[n,4] <0.05, 
                       sum_fem$coefficients[2,4],
                       NA)
          p3 <- ifelse(sum_int$coefficients[n,4] <0.05, 
                       sum_man$coefficients[2,4], 
                       NA) 
          
          r_value <- sum_nor$adj.r.squared
          f_value <- sum_nor$fstatistic[1]
          
          upper <- coef + sum_nor$coefficients[2,2]*1.96
          lower <- coef - sum_nor$coefficients[2,2]*1.96
          
          lin2[counter,] <- rbind(Outcome= a, 
                                  lipidclass = b,
                                  Pvalue= p,
                                  Estimate = coef,
                                  Upper = upper,
                                  Lower = lower,
                                  Nrow = nro,
                                  estimate_f = coef2, 
                                  p_f = p2, 
                                  estimate_m = coef3, 
                                  p_m = p3,
                                  p_inter = p_in,
                                  adj_r = r_value, 
                                  f_stat = f_value, 
                                  age_inter = NA, 
                                  p_age = NA, 
                                  padj = NA, 
                                  padj_m = NA, 
                                  padj_f = NA, 
                                  p_nyholt = NA, 
                                  model = method
          ) 
          
          counter = counter+1
        }
      } 
      
     #lin2$padj[lin2$Outcome == a] <- p.adjust(as.numeric(lin2$Pvalue[lin2$Outcome == a]), method = "fdr", n = length(lin2$Pvalue[lin2$Outcome == a]))
      
    #  lin2$padj_m[lin2$Outcome == a] <-p.adjust(as.numeric(lin2$p_m[lin2$Outcome == a]), method = "fdr", n=length(lin2$p_m[!is.na(lin2$p_m) & lin2$Outcome == a]))
      
    #  lin2$padj_f[lin2$Outcome == a] <-p.adjust(as.numeric(lin2$p_f[lin2$Outcome == a]), method = "fdr", n=length(lin2$p_f[!is.na(lin2$p_f) & lin2$Outcome == a]))
      
      
      
      
    }
  
  lin2$padj <- p.adjust(as.numeric(lin2$Pvalue), method = "fdr", n = length(lin2$Pvalue))
  
  lin2$padj_m <-p.adjust(as.numeric(lin2$p_m), method = "fdr", n=length(lin2$p_m[!is.na(lin2$p_m)]))
  
  lin2$padj_f <-p.adjust(as.numeric(lin2$p_f), method = "fdr", n=length(lin2$p_f[!is.na(lin2$p_f)]))
  
    lin2
}

linear_models_nointer <- function(data, method, lipids, DV) { 
  
  # MAking the dataframe 
  lin2 <- data.frame(Outcome = NA, 
                     lipidclass = NA,  
                     Pvalue = NA, 
                     Estimate = NA, 
                     Upper = NA, 
                     Lower = NA, 
                     Nrow = NA, 
                     adj_r = NA, 
                     f_stat = NA, 
                     padj = NA, 
                     p_nyholt = NA, 
                     model = NA)
  
  counter = 1 #This allows us to move the row one up later in the formula, so it doesn't overwrite data
  
  for (a in DV) {
    for(b in names(lipids)) {
      
      if(sum(!is.na(data[[b]][complete.cases(data[[a]])]) ==TRUE) > 0.10*nrow(data)) { #This compares all individual values of b to all individual values of a that are both non na (complete case or not na). It selects the variable if the sum of them is larger than 30.
        
        fit <- lm(formula=paste(a,"~", b, sep=""), 
                  data=data, 
                  na.action=na.exclude)
  
        
        
        
        nro <- fit$model %>% nrow() #On how many participants is it based
        
        sum_nor <- summary(fit)

        n <- nrow(sum_nor$coefficients)
        
        coef <- sum_nor$coefficients[2,1]
        
        p <- sum_nor$coefficients[2,4]
    
        r_value <- sum_nor$adj.r.squared
        f_value <- sum_nor$fstatistic[1]
        
        upper <- coef + sum_nor$coefficients[2,2]*1.96
        lower <- coef - sum_nor$coefficients[2,2]*1.96
        
        lin2[counter,] <- rbind(Outcome= a, 
                                lipidclass = b,
                                Pvalue= p,
                                Estimate = coef,
                                Upper = upper,
                                Lower = lower,
                                Nrow = nro,
                                adj_r = r_value, 
                                f_stat = f_value, 
                                padj = NA, 
                                p_nyholt = NA, 
                                model = method
        ) 
        
        counter = counter+1
      }
    } 
    
    lin2$padj[lin2$Outcome == a] <- p.adjust(as.numeric(lin2$Pvalue[lin2$Outcome == a]), method = "fdr", n = length(lin2$Pvalue[lin2$Outcome == a]))
    
    
    
  }
  lin2
}

#Overview significant associations #### 

overview_function_tot <- function(data) {
  
  data %>%
    mutate(significant = ifelse(padj < 0.05, 1, 0),
      estimate = ifelse(Estimate < 0 & padj < 0.05, 1, 0),
      tot = 1) %>%
    dplyr::select(Outcome, MP, significant, carb1, estimate, Estimate, tot, padj) %>%
    filter(padj < 0.05) %>%
    group_by(carb1, MP, Outcome) %>%
    mutate(significant = sum(significant),
      negative = sum(estimate),
      positive = significant - negative,
      perc_neg = round((negative / significant) * 100, 2),
      total = sum(tot),
      MP = ifelse(MP == FALSE, "Absolute", "mol%")) %>%
    mutate(min_n = ifelse(negative > 0, round(min(Estimate[Estimate < 0]), 2), NA),
      max_n = ifelse(negative > 0, round(max(Estimate[Estimate < 0]), 2), NA),
      min_p = ifelse(positive > 0, round(min(Estimate[Estimate > 0]), 2), NA),
      max_p = ifelse(positive > 0, round(max(Estimate[Estimate > 0]), 2), NA)) %>%
    dplyr::select(Outcome, MP, carb1, significant, negative, positive,perc_neg, min_n, max_n, min_p, max_p, total) %>%
    filter(!duplicated(Outcome)) %>%
    mutate(combined_neg = ifelse(negative > 1,
                                 paste0(negative, " [", min_n, "; ", max_n, "]"),
                                 paste0(negative, "[", min_n, "]")),
      combined_pos = ifelse(positive > 1,
                            paste0(positive, " [", min_p, "; ", max_p, "]"),
                            paste0(positive, "[", max_p, "]")),
      order = case_when(
        carb1 == 12 ~ 1,
        carb1 == 14 ~ 2,
        carb1 == 15 ~ 3,
        carb1 == 16 ~ 4,
        carb1 == 17 ~ 5,
        carb1 == 18 ~ 6,
        carb1 == 20 ~ 7,
        carb1 == 22 ~ 8,
        carb1 == 24 ~ 9,
        carb1 == 26 ~ 10,
        TRUE        ~ 11)) %>%
    ungroup() %>%
    group_by(Outcome, MP) %>%
    arrange(order, .by_group = TRUE)
  
} 

overview_function_sat <- function(data) { 
  
  data %>%
    mutate(significant = ifelse(padj < 0.05, 1, 0),
           estimate = ifelse(Estimate < 0 & padj < 0.05, 1, 0),
           tot = 1) %>%
    dplyr::select(Outcome, MP, significant, bond1, estimate,Estimate, tot, Pvalue, padj) %>%
    group_by(Outcome, MP, bond1) %>%
    mutate(significant = sum(significant),
           negative = sum(estimate),
           positive = significant - negative,
           perc_neg = round((negative / significant) * 100, 2),
           total = sum(tot),
           MP = ifelse(MP == FALSE, "Absolute", "mol%")) %>%
    filter(padj < 0.05) %>%
    mutate(min_n = ifelse(negative > 0, round(min(Estimate[Estimate < 0]), 2), NA),
           max_n = ifelse(negative > 0, round(max(Estimate[Estimate < 0]), 2), NA),
           min_p = ifelse(positive > 0, round(min(Estimate[Estimate > 0]), 2), NA),
           max_p = ifelse(positive > 0, round(max(Estimate[Estimate > 0]), 2), NA)) %>%
    dplyr::select(Outcome, MP, significant, bond1, negative, positive, perc_neg, min_n, max_n, min_p, max_p, total) %>%
    filter(!duplicated(Outcome)) %>%
    mutate(combined_neg = ifelse(negative > 1,
                                 paste0(negative, " [", min_n, "; ", max_n, "]"),
                                 paste0(negative, "[", min_n, "]")),
           combined_pos = ifelse(positive > 1,
                                 paste0(positive, " [", min_p, "; ", max_p, "]"),
                                 paste0(positive, "[", max_p, "]")),
           order = case_when(bond1 == 0 ~ 1,
                             bond1 == 1 ~ 2,
                             bond1 == 2 ~ 3,
                             bond1 == 3 ~ 4,
                             bond1 == 4 ~ 5,
                             bond1 == 5 ~ 6,
                             TRUE ~ 7)) %>%
    ungroup() %>%
    group_by(Outcome, MP) %>%
    arrange(order, .by_group = TRUE)
  
  
  
}


overview_function_length <- function(data) { 
  
  data %>%
    mutate(significant = ifelse(padj < 0.05, 1, 0),
           estimate = ifelse(Estimate < 0 & padj < 0.05, 1, 0),
           tot = 1) %>%
    dplyr::select(Outcome, MP, significant, carb1, estimate,Estimate, tot, Pvalue, padj) %>%
    group_by(Outcome, MP, carb1) %>%
    mutate(significant = sum(significant),
           negative = sum(estimate),
           positive = significant - negative,
           perc_neg = round((negative / significant) * 100, 2),
           total = sum(tot),
           MP = ifelse(MP == FALSE, "Absolute", "mol%")) %>%
    filter(padj < 0.05) %>%
    mutate(min_n = ifelse(negative > 0, round(min(Estimate[Estimate < 0]), 2), NA),
           max_n = ifelse(negative > 0, round(max(Estimate[Estimate < 0]), 2), NA),
           min_p = ifelse(positive > 0, round(min(Estimate[Estimate > 0]), 2), NA),
           max_p = ifelse(positive > 0, round(max(Estimate[Estimate > 0]), 2), NA)) %>%
    dplyr::select(Outcome, MP, significant, carb1, negative, positive, perc_neg, min_n, max_n, min_p, max_p, total) %>%
    filter(!duplicated(Outcome)) %>%
    mutate(combined_neg = ifelse(negative > 1,
                                 paste0(negative, " [", min_n, "; ", max_n, "]"),
                                 paste0(negative, "[", min_n, "]")),
           combined_pos = ifelse(positive > 1,
                                 paste0(positive, " [", min_p, "; ", max_p, "]"),
                                 paste0(positive, "[", max_p, "]")),
           order = case_when(carb1 == 12 ~ 1,
                             carb1 == 14 ~ 2,
                             carb1 == 15 ~ 3,
                             carb1 == 16 ~ 4,
                             carb1 == 17 ~ 5,
                             carb1 == 18 ~ 6,
                             carb1 == 20 ~ 7,
                             carb1 == 22 ~ 8,
                             carb1 == 24 ~ 9,
                             carb1 == 26 ~ 10,
                             TRUE        ~ 11)
  ) %>%
  ungroup() %>%
  group_by(Outcome, MP) %>%
  arrange(order, .by_group = TRUE)

  
  
}



overview_function_class <- function(data) { 
  
  data %>%
    mutate(significant = ifelse(padj < 0.05, 1, 0),
           estimate = ifelse(Estimate < 0 & padj < 0.05, 1, 0),
           tot = 1) %>%
    dplyr::select(Outcome, MP, significant, class, estimate,Estimate, tot, Pvalue, padj) %>%
    group_by(Outcome, MP, class) %>%
    mutate(significant = sum(significant),
           negative = sum(estimate),
           positive = significant - negative,
           perc_neg = round((negative / significant) * 100, 2),
           total = sum(tot),
           MP = ifelse(MP == FALSE, "Absolute", "mol%")) %>%
    filter(padj < 0.05) %>%
    mutate(min_n = ifelse(negative > 0, round(min(Estimate[Estimate < 0]), 2), NA),
           max_n = ifelse(negative > 0, round(max(Estimate[Estimate < 0]), 2), NA),
           min_p = ifelse(positive > 0, round(min(Estimate[Estimate > 0]), 2), NA),
           max_p = ifelse(positive > 0, round(max(Estimate[Estimate > 0]), 2), NA)) %>%
    dplyr::select(Outcome, MP, significant, class, negative, positive, perc_neg, min_n, max_n, min_p, max_p, total) %>%
    filter(!duplicated(Outcome)) %>%
    mutate(combined_neg = ifelse(negative > 1,
                                 paste0(negative, " [", min_n, "; ", max_n, "]"),
                                 paste0(negative, "[", min_n, "]")),
           combined_pos = ifelse(positive > 1,
                                 paste0(positive, " [", min_p, "; ", max_p, "]"),
                                 paste0(positive, "[", max_p, "]")),
           order = case_when(class == "MAG"  ~ 1,
                             class == "DAG"  ~ 2,
                             class == "TAG"  ~ 3,
                             class == "CE"   ~ 4,
                             class == "PC"   ~ 5,
                             class == "PE"   ~ 6,
                             class == "PE_P" ~ 7,
                             class == "PE_O" ~ 8,
                             class == "PI"   ~ 9,
                             class == "LPE"  ~ 10,
                             class == "LPC"  ~ 11,
                             class == "CER"  ~ 12,
                             class == "DCER" ~ 13,
                             class == "HCER" ~ 14,
                             class == "LCER" ~ 15,
                             class == "SM"   ~ 16,
                             TRUE            ~ 17)) %>%
    ungroup() %>%
    group_by(Outcome, MP) %>%
    arrange(order, .by_group = TRUE)
  
  
}



#Plotting#### 


#Geom_plot / scatterplot 

function_gg <- function(data, jitter) { 
  
  #Subset for the interaction term significant and not significant 
  
  
  carbons <- ifelse(data$class == "TAG", as.numeric(data$TAG_carb), as.numeric(data$total_carb))
  bonds <- ifelse(data$class == "TAG", as.numeric(data$TAG_bond), as.numeric(data$total_bonds))
  class <- paste(unique(data$class))
  mol <- ifelse(data$MP == TRUE, "Composition", "Concentration")
  model <- paste(unique(data$model))
  

  
  #Naming the outcome variables for graphs with multiple outcomes
  data$Outcome[data$Outcome == "MRI_ASEG_WM_FS6_R1"] <- "White matter volume"
  data$Outcome[data$Outcome == "MRI_ASEG_TBV_FS6_R1"] <- "Total brain volume"
  data$Outcome[data$Outcome == "global_cort_thickness"] <- "Cortical thickness"
  data$Outcome[data$Outcome == "MRI_ASEG_GM_FS6_R1"] <- "Grey matter volume"

  data$Outcome <- factor(data$Outcome, levels = c("Cortical thickness", "Total brain volume", "Grey matter volume", "White matter volume"))
  
  
  #Categorizing the p value 
  Cat_pvalue <- as.numeric(data$padj)
  Cat_pvalue[data$padj >= 0.05] <- "p > 0.05"
  Cat_pvalue[data$padj < 0.05] <- "p < 0.05"

  
  #New order in the pvalue 
  
  Cat_pvalue <- factor(Cat_pvalue, levels = c("p > 0.05", "p < 0.05"))
  
  
  if(jitter == "jitter") { #This is for lipids that have a lot of species, so we need to jitter in order to see them 
    
  plot <- ggplot(data, aes(x=as.factor(carbons), y= as.factor(bonds))) + 
    geom_point(aes(size = Cat_pvalue, color = as.numeric(Estimate)), position = "jitter") + 
    scale_colour_gradient2(low= "blue", mid = "white", high = "darkred", limits= c(-0.13, 0.13)) + 
    labs(x = "Carbons", y="Bonds", size = "FDR-corrected p-value", color = "Estimate") + 
    theme_bw() + 
    theme(axis.text= element_text(size=10, face= "bold"), legend.title=element_text(size=15)) + 
    facet_grid(cols= vars(Outcome)) + 
    theme(strip.text.x = element_text(size = 15), strip.text.y = element_text(size = 15)) +
    theme(axis.text=element_text(size=18, face = "bold"),
          axis.title=element_text(size=18,face="bold")) +
    theme(legend.title = element_text(size=15, face="bold"))+
    theme(legend.text = element_text(size=15, face="bold")) + 
    theme(plot.title = element_text(size=18, face= "bold"), 
          plot.subtitle = element_text(size=13, face= "italic")) + 
    theme_pubr() +
    theme(legend.position  = "bottom") + 
    theme(text = element_text(size = 20), axis.text = element_text(size = 20)) + 
    theme(text=element_text(family="Helvetica")) + 
    theme(legend.key.size = unit(1.5, "cm"))
  
  } 
  
  if(jitter == "") { #For the lipids that do not need to be jittered, so PCs
    
    
    plot <- ggplot(data, aes(x=as.factor(carbons), y= as.factor(bonds))) + 
      geom_point(aes(size = Cat_pvalue, color = as.numeric(Estimate))) + 
      scale_colour_gradient(low= "blue", high = "darkred") + 
      labs(x = "Carbons", y="Bonds", size = "P value", color = "Estimate") + 
      theme_bw() + 
      theme(axis.text= element_text(size=10, face= "bold"), legend.title=element_text(size=15)) + 
      ggtitle(paste(mol, "of ", class, "in relation to in relation to brain outcomes", "(", model, ")"), "By number of double bonds and carbon atoms total fatty acid tails") + 
      facet_grid(rows= vars(Outcome)) + 
      theme(strip.text.x = element_text(size = 15), strip.text.y = element_text(size = 15)) +
      theme(axis.text=element_text(size=18, face = "bold"),
            axis.title=element_text(size=18,face="bold")) +
      theme(legend.title = element_text(size=15, face="bold"))+
      theme(legend.text = element_text(size=15, face="bold")) + 
      theme(plot.title = element_text(size=18, face= "bold"), 
            plot.subtitle = element_text(size=13, face= "italic")) + 
      theme_pubr() +
      theme(legend.position  = "right") + 
      theme(text = element_text(size = 15), axis.text = element_text(size = 15))
  

  }
  
  plot
    
    
  
}


#Heatmap 


heatmap_function <- function(data) { 
  
  model <- paste(unique(data$model))
  
  data$Outcome[data$Outcome == "MRI_ASEG_WM_FS6_R1"] <- "White matter volume"
  data$Outcome[data$Outcome == "MRI_ASEG_TBV_FS6_R1"] <- "Total brain volume"
  data$Outcome[data$Outcome == "global_cort_thickness"] <- "Cortical thickness"
  data$Outcome[data$Outcome == "MRI_ASEG_GM_FS6_R1"] <- "Grey matter volume"

  data$Outcome <- factor(data$Outcome, levels = c("Cortical thickness", "Total brain volume", "Grey matter volume", "White matter volume"))
  
  data$MP[data$MP == "TRUE"] <- "Mol%"
  data$MP[data$MP == "FALSE"] <- "Micromol"
  
  
  data$Class2 <- ifelse(data$class== "TAG", paste(data$class, data$TAG_carb), paste(data$class))
  data$Class3 <- paste(data$class, "(", data$total_carb, ":", data$total_bond, ")")
  
  
  data$Class2[data$Class2 == "TAG NA"] <- "TAG"
  
  data$Class2 <- factor(data$Class2, levels = c("PC", "PE", "PE_P", "PE_O", "PI", "LPC", "LPE", "SM", "CER", "DCER", "HCER", "LCER", "CE", "MAG", "DAG", "TAG 36", "TAG 38", "TAG 40", "TAG 42", "TAG 44", "TAG 45", "TAG 46", "TAG 47", "TAG 48", "TAG 49", "TAG 50", "TAG 51", "TAG 52", "TAG 53", "TAG 54", "TAG 55", "TAG 56", "TAG 57", "TAG 58", "TAG 60", "TAG", "TOTAL"))
  
  data$fat <- paste(data$carb1, data$bond1, sep = ":")
  
  data$cat <- NA
  data$cat[data$class == "CE" | data$class == "TAG" | data$class == "DAG" | data$class == "MAG" | data$class == "FFA"] <- "Neutral Lipids"
  data$cat[data$class == "CER" | data$class == "HCER" | data$class == "LCER" | data$class == "DCER" | data$class == "SM"] <- "Sphingolipids" 
  data$cat[data$class == "PC" | data$class == "PE" | data$class == "PE_P" | data$class == "PE_O" | data$class == "PI" | data$class == "LPC" | data$class == "LPE"] <- "Phospholipids"
  data$cat[data$class == "TOTAL"] <- "Totals"

  data %>% 

    filter(!is.na(carb1)) %>% 
    filter(as.numeric(padj) < 0.05) %>% 
    ggplot(aes(x=as.factor(carb1), y=Class2, fill=as.numeric(Estimate))) +
    geom_tile() + 
    scale_fill_distiller(palette = "RdBu", limits = c(-0.3, 0.3), breaks = seq(-0.2, 0.2, by = 0.1)) +
    labs(x="Number of carbons in one fatty acid tail", y="Lipid class", fill = "Estimate") + 
    theme_bw() +
    theme(axis.text=element_text(size=10, face = "bold"),legend.title=element_text(size= 8)) + 
    labs_pubr() + 
    facet_grid(cols= vars(Outcome)) +
    theme_pubclean()+ 
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) + 
    theme_pubr() + 
    theme(legend.position = "right") + 
    theme(text = element_text(size = 20), axis.text = element_text(size = 20)) + 
    theme(text=element_text(family="Helvetica")) +
    theme(panel.spacing = unit(2, "lines")) + 
    theme(legend.key.size = unit(1.5, "cm"))
  
  
  
  
  
}

#Heatmap 2 

heatmap_function_bonds <- function(data) { 
  
  model <- paste(unique(data$model))
  
  #Relabeling the outcome variable 
  
  data$Outcome[data$Outcome == "MRI_ASEG_WM_FS6_R1"] <- "White matter volume"
  data$Outcome[data$Outcome == "MRI_ASEG_TBV_FS6_R1"] <- "Total brain volume"
  data$Outcome[data$Outcome == "global_cort_thickness"] <- "Cortical thickness"
  data$Outcome[data$Outcome == "MRI_ASEG_GM_FS6_R1"] <- "Grey matter volume"

  data$Outcome <- factor(data$Outcome, levels = c("Cortical thickness", "Total brain volume", "Grey matter volume", "White matter volume"))
  
  #Relabeling the MP variable 
  data$MP[data$MP == "TRUE"] <- "Mol%"
  data$MP[data$MP == "FALSE"] <- "Micromol"
  
  
  #Identifying classes and categories 
  data$Class2 <- ifelse(data$class== "TAG", paste(data$class, data$TAG_carb), paste(data$class))
  
  data$Class2[data$Class2 == "TAG NA"] <- "TAG"
  
  data$Class2 <- factor(data$Class2, levels = c("PC", "PE", "PE_P", "PE_O", "PI", "LPC", "LPE", "SM", "CER", "DCER", "HCER", "LCER", "CE", "MAG", "DAG", "TAG 36", "TAG 38", "TAG 40", "TAG 42", "TAG 44", "TAG 45", "TAG 46", "TAG 47", "TAG 48", "TAG 49", "TAG 50", "TAG 51", "TAG 52", "TAG 53", "TAG 54", "TAG 55", "TAG 56", "TAG 57", "TAG 58", "TAG 60", "TAG", "TOTAL"))
  
  data$cat <- NA
  data$cat[data$class == "CE" | data$class == "TAG" | data$class == "DAG" | data$class == "MAG" | data$class == "FFA"] <- "Neutral Lipids"
  data$cat[data$class == "CER" | data$class == "HCER" | data$class == "LCER" | data$class == "DCER" | data$class == "SM"] <- "Sphingolipids" 
  data$cat[data$class == "PC" | data$class == "PE" | data$class == "PE_P" | data$class == "PE_O" | data$class == "PI" | data$class == "LPC" | data$class == "LPE"] <- "Phospholipids"
  data$cat[data$class == "TOTAL"] <- "Totals"
  
  #plotting the heatmap, for all variables, because it concerns the totals 
  
  data %>% 
    filter(!is.na(carb1)) %>% 
    filter(as.numeric(padj) < 0.05) %>% 
    ggplot(aes(x=as.factor(bond1), y=Class2, fill=as.numeric(Estimate))) +
    geom_tile() + 
    scale_fill_distiller(palette = "RdBu", limits = c(-0.3, 0.3), breaks = seq(-0.2, 0.2, by = 0.1)) +
    labs(x="Number of bonds in one fatty acid tail", y="Lipid class", fill = "Estimate") + 
    theme_bw() +
    theme(axis.text=element_text(size=10, face = "bold"),legend.title=element_text(size= 8)) + 
    labs_pubr() + 
    facet_grid(cols= vars(Outcome)) +
    theme_pubclean()+ 
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) + 
    theme_pubr() + 
    theme(legend.position = "right") + 
    theme(text = element_text(size = 20), axis.text = element_text(size = 20)) + 
    theme(text=element_text(family="Helvetica")) +
    theme(panel.spacing = unit(2, "lines")) +
    theme(legend.key.size = unit(1.5, "cm"))
  
}



#Forest plot total fa composites 


totals_forest_plot <- function(data, mol) { #Can specify the absolute (F) or relative (T) concentration in the function. This will be used to filter in the plot
  
  #Creating a new name for the fatty acids 
  data$newname <- paste(data$total_carb, ":", data$total_bonds, sep = "")
  
  #Pasting the model for the title 
  #model <- paste(unique(data$model))
  
  #Renaming the outcome variable 
  data$Outcome[data$Outcome == "MRI_ASEG_WM_FS6_R1"] <- "White matter volume"
  data$Outcome[data$Outcome == "MRI_ASEG_TBV_FS6_R1"] <- "Total brain volume"
  data$Outcome[data$Outcome == "global_cort_thickness"] <- "Cortical thickness"
  data$Outcome[data$Outcome == "MRI_ASEG_GM_FS6_R1"] <- "Grey matter volume"
  
  #Refactoring it to change the order in the plot 
  data$Outcome <- factor(data$Outcome, levels = c("Cortical thickness", "Total brain volume", "Grey matter volume", "White matter volume"))
  
  #Pasting whether it is relative or absolute for  ggtitle 
  mol2 <- ifelse(mol == T, "mol%", "nmol")
  
  #Categorizing the p value 
  data$p_cat <- NA
  data$p_cat[as.numeric(data$padj) <0.05] <- "FDR adjusted p<0.05"
  data$p_cat[as.numeric(data$padj) >= 0.05 & as.numeric(data$Pvalue) < 0.05] <- "p <0.05"
  data$p_cat[as.numeric(data$Pvalue) >= 0.05] <- "p > 0.05"
  
  #Creating the forest plot, only for the ones that are total FA composites 
  plot <- data %>%
    filter(grepl("TOTAL", class)) %>% 
    filter(MP == mol) %>%
    ggplot(aes(x=as.numeric(Estimate), y=newname, colour = p_cat, xmin=as.numeric(Lower), xmax=as.numeric(Upper))) +
    geom_point(size=2, position=position_dodge2(width=0.75, padding=0.75, preserve="total")) + 
    geom_errorbar(width=.4) + 
    scale_colour_manual(values = c("FDR adjusted p<0.05" = "grey2", "p <0.05" = "grey50", "p > 0.05" = "grey85")) +
    geom_vline(xintercept= 0, lty=2, colour="darkgrey") +
    theme_pubclean() +
    labs(x= "Beta estimate", y= "Fatty acid tail", colour = "p-value") + 
    facet_grid(cols = vars(Outcome)) + 
    theme_pubr() + 
    theme(legend.position = "right") + 
    theme(text = element_text(size = 20), axis.text = element_text(size = 20)) + 
    theme(text=element_text(family="Helvetica")) 
  
  
  plot
  
  
}



#Volcano plots 

volcano_plot_function_size <- function(data, mol) { #mol specifies whether it should be abs or rel, and filters the data used for it 
  
  
  #Colours 
  library(RColorBrewer)
  
  #Vector with the colournames for sphingo, neutral and phospholipids separately 
  colours <- c("#B35806", "#FEE0B6", "#D8DAEB", "#542788", #neutral
               "#B2182B", "#EF8A62", "#FDDBC7", "#F7F7F7", "#D1E5F0", "#67A9CF", "#2166AC", #phospho
               "#F1EEF6", "#D4B9DA", "#C994C7", "#E7298A", "#91003F")
  
  
  #For the title 
  model <- paste(unique(data$model))
  mol2 <- ifelse(mol == T, "Mol%", "Absolute concentrations")
  
  
  #Classifying p value 
  
  data$Significance <- data$padj 
  data$Significance[data$padj >= 0.05] <- "p>0.05"
  data$Significance[data$padj < 0.05 & data$padj >= 0.01] <- "p<0.05" 
  data$Significance[data$padj < 0.01] <- "p<0.01" 
  
  #Categoriziing the enrichment 
  
  data$enrich[is.nan(data$enrich)] <- 0
  data$enrich_cat <- cut(as.numeric(data$enrich), 
                         breaks=c(-Inf, 1, 2, 3, Inf), 
                         labels=c("<1",">1",">2", ">3"))
  
  
  
  #Categorizing the lipids
  data$cat <- NA
  data$cat[data$class == "CE" | data$class == "TAG" | data$class == "DAG" | data$class == "MAG" | data$class == "FFA"] <- "Neutral Lipids"
  
  data$cat[data$class == "CER" | data$class == "HCER" | data$class == "LCER" | data$class == "DCER" | data$class == "SM"] <- "Sphingolipids" 
  data$cat[data$class == "PC" | data$class == "PE" | data$class == "PE_P" | data$class == "PE_O" | data$class == "PI" | data$class == "LPC" | data$class == "LPE"] <- "Phospholipids"
  
  
  data$cat <- factor(data$cat, levels=c("Neutral Lipids", "Sphingolipids", "Phospholipids"))
  
  #Naming the outcome variables
  data$Outcome[data$Outcome == "MRI_ASEG_WM_FS6_R1"] <- "White matter volume"
  data$Outcome[data$Outcome == "MRI_ASEG_TBV_FS6_R1"] <- "Total brain volume"
  data$Outcome[data$Outcome == "global_cort_thickness"] <- "Cortical thickness"
  data$Outcome[data$Outcome == "MRI_ASEG_GM_FS6_R1"] <- "Grey matter volume"

  data$Outcome <- factor(data$Outcome, levels = c("Cortical thickness", "Total brain volume", "Grey matter volume", "White matter volume"))
  
  
  #Refactoring the classes 
  data$class <- factor(data$class, levels = c("CE", "MAG", "DAG", "TAG", "SM", "CER", "DCER", "HCER", "LCER", "TOTAL", "PC", "PE", "PI", "PE_P", "PE_O", "LPC", "LPE"))
  
  data$class[is.na(data$class)] <- "TOTAL"
  
  
  ggplot() +
    geom_point(data=data[data$class != "TOTAL" & data$MP == mol,], aes(x=as.numeric(Estimate), y=-log(as.numeric(padj)), color=factor(class), size=factor(enrich_cat))) + 
    scale_color_manual(values = colours) + 
    geom_point(data=data[data$class != "TOTAL" & data$MP ==mol,] %>% filter(as.numeric(padj) > 0.05), aes(x=as.numeric(Estimate), y=-log(as.numeric(padj)), size=factor(enrich_cat)), color = "grey") + 
    geom_hline(yintercept=-log(0.05), color= "grey") + 
    scale_size_manual(values = c("<1" = 3, ">1"=5, ">2" = 7, ">3" = 9, 1)) + 
    xlab("Effect estimates") +
    theme(axis.text=element_text(size=18, face = "bold"),
          axis.title=element_text(size=18,face="bold")) +
    theme(legend.title = element_text(size=15, face="bold"))+
    theme(legend.text = element_text(size=15, face="bold")) + 
    theme(plot.title = element_text(size=18, face= "bold"), 
          plot.subtitle = element_text(size=13, face= "italic")) + 
    theme(legend.position = "right") + 
    guides(size = guide_legend(order=2), colour = guide_legend(order=1)) + 
    facet_grid(rows = vars(model), cols= vars(Outcome), scales = "free_y") + 
    ylab("-log(p)") + 
    scale_x_continuous(labels = scales::number_format(accuracy=0.1, decimal.mark= ',')) + 
    labs(color="Lipid class", size = "Enrichment") + 
    theme(strip.text.x = element_text(size = 20), strip.text.y = element_text(size = 20)) +
    theme_pubr() +
    theme(legend.position  = "top") + 
    theme(text = element_text(size = 20), axis.text = element_text(size = 20)) + 
    theme(text=element_text(family="Helvetica")) 
  
  
}





  