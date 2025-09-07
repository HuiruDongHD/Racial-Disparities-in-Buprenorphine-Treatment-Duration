library(readxl)
library(data.table)
library(lubridate) 
library(tidyverse)
library(AdhereR)
library(ggpubr)
library(tableone)
library(svglite)



################################################################################

### The following steps were followed to read and clean LRx IQVIA data and construct treatment episodes

### STEP1: FIND BUPRENORPHINE PRODUCT ID

# Lookup lists
lookup_drug_class = data.table(read_excel("\\\\rfawin.partners.org\\mgh-itafisma\\IQVIA\\lookup_lists.xlsx", sheet = "drug_classes"))

# Filter down to buprenorphine only from the lookup lists
list_bup_mkted_prod_name = lookup_drug_class[Class2=="buprenorphine",MKTED_PROD_NM]

# Read in product information
d_product = fread("\\\\rfawin.partners.org\\mgh-itafisma\\IQVIA\\Product.gz")

# Get the product IDs for the buprenorphine from the product data where the MKTED_PROD_NM matches
Bup_productID_NM = d_product[MKTED_PROD_NM %in% list_bup_mkted_prod_name,c("PRODUCT_ID", "MKTED_PROD_NM","USC_CD", "USC_DESC") ]

# Only select the records with USC_CD=78340
Bup_product_select = Bup_productID_NM[USC_CD==78340,]

list_bup_PRODUCT_ID = Bup_product_select$PRODUCT_ID
# 165 unique product_id

Bup_NM = Bup_product_select[,c("PRODUCT_ID", "MKTED_PROD_NM")]


### STEP2: FILTER RX DATA WITH PRODUCT ID

# Read in Rx data filtering by the buprenorphine products

filenum_rx = c("2002_2013",seq(2014, 2021, 1))
datanames_rx = paste("FACT_RX_", filenum_rx, sep='')


for(i in 1:length(datanames_rx))
{
  assign (
    datanames_rx[i], 
    fread(file = paste("\\\\rfawin.partners.org\\mgh-itafisma\\IQVIA\\Rx_data\\", datanames_rx[i], sep=""),
          select = c("SVC_DT", "PATIENT_ID", "PRODUCT_ID", "DAYS_SUPPLY_CNT",
                     "PAT_ZIP3", "CHNL_CD", "PAY_TYP_DESC"), quote="")
    [PRODUCT_ID %in% list_bup_PRODUCT_ID]
  )
} 

FACT_RX_2002_2021 = rbind (FACT_RX_2002_2013, FACT_RX_2014, FACT_RX_2015, 
                           FACT_RX_2016, FACT_RX_2017, FACT_RX_2018, 
                           FACT_RX_2019, FACT_RX_2020, FACT_RX_2021)

# Merge in the product marketed name
Rx_buprenorphine_2002_2021 = merge (FACT_RX_2002_2021, Bup_NM, by="PRODUCT_ID", all.x = TRUE)

fwrite(Rx_buprenorphine_2002_2021, file="C:\\Users\\hd820\\OneDrive - Mass General Brigham\\Data Repository\\IQVIA_analysis\\[P1] MOUD\\Buprenorphine episode\\Data\\RX_buprenorphine_2002_2021_15March2022.csv")


### STEP3: LRX DATA CLEANING

d_rx_bup = fread("C:\\Users\\hd820\\OneDrive - Mass General Brigham\\Data Repository\\IQVIA_analysis\\[P1] MOUD\\Buprenorphine episode\\Data\\RX_buprenorphine_2002_2021_15March2022.csv")

# Convert service to date
d_rx_bup$SVC_DT_date = format(ymd(d_rx_bup$SVC_DT), "%m/%d/%Y")

# Order rows by SVC_DT
setorder(d_rx_bup, PATIENT_ID, SVC_DT)


# Clean variable DAYS_SUPPLY_CNT

# Check distribution of DAYS_SUPPLY_CNT
summary(d_rx_bup$DAYS_SUPPLY_CNT)
# 39 missing value

d_rx_bup[!is.na(DAYS_SUPPLY_CNT)] %>% dplyr::summarize(
  quants = quantile(DAYS_SUPPLY_CNT, probs = c(0.5, 0.75, 0.95, 0.99, 0.995, 0.999,0.9995)))

mean(d_rx_bup[!is.na(DAYS_SUPPLY_CNT),] $DAYS_SUPPLY_CNT)

# Replace missing value ones as median value: 14 days
d_rx_bup$DAYS_SUPPLY_CNT[is.na(d_rx_bup$DAYS_SUPPLY_CNT)] = 14

# Replace negative and 0 value ones as median value: 14 days
nrow(d_rx_bup[DAYS_SUPPLY_CNT<=0])
d_rx_bup$DAYS_SUPPLY_CNT[d_rx_bup$DAYS_SUPPLY_CNT<=0] = 14

# Make 0.6% of the data MAX at 90 days
nrow(d_rx_bup[DAYS_SUPPLY_CNT>90])/nrow(d_rx_bup)*100
d_rx_bup$DAYS_SUPPLY_CNT[d_rx_bup$DAYS_SUPPLY_CNT>90] = 90


# Remove duplicated records
d_rx_bup_rev = d_rx_bup[!duplicated(d_rx_bup)]
# 0.3% duplicated records
nrow(d_rx_bup_rev)/nrow(d_rx_bup)*100
# 32,075,066 obs


## STEP4: DEFINE TREATMENT EPISODE 

gap = c(7, 14, 30, 60, 180)

gap = c(14,30,60)

# Compute the treatment episodes:
for (i in 1:length(gap)){
  
  Bup_episode=compute.treatment.episodes(
    d_rx_bup_rev,
    ID.colname="PATIENT_ID",
    event.date.colname="SVC_DT_date",
    event.duration.colname="DAYS_SUPPLY_CNT",
    carryover.within.obs.window = TRUE, 
    medication.change.means.new.treatment.episode = FALSE,
    maximum.permissible.gap = gap[i], 
    maximum.permissible.gap.unit = "days", 
    followup.window.start = 0, 
    followup.window.start.unit = "days",
    #Just to allow long enough duration to include the medication carryover time
    followup.window.duration = 365 * 24,  
    followup.window.duration.unit = "days",
    date.format = "%m/%d/%Y")
  
  fwrite(Bup_episode, 
         file=paste("C:\\Users\\hd820\\OneDrive - Mass General Brigham\\Data Repository\\IQVIA_analysis\\[P1] MOUD\\Buprenorphine episode\\Result\\Varying gaps\\Bup_episode_", gap[i], "_21Jul2022.csv",sep=""))
  
}



################################################################################

### READ DATA AND MERGE FILES

# Read in episode data

episode=fread("C:\\Users\\hd820\\OneDrive - Mass General Brigham\\Data Repository\\IQVIA_analysis\\[P1] MOUD\\Buprenorphine episode\\Result\\Varying gaps\\Bup_episode_14_21Jul2022.csv")
# 2,900,654 episodes

# Sort episode data
setorder(episode,PATIENT_ID, episode.ID)

# Read in patient data
d_patient = fread(file = "\\\\rfawin.partners.org\\mgh-itafisma\\IQVIA\\Patient.gz",
                  select = c("PATIENT_ID","PAT_BRTH_YR_NBR","PAT_BRTH_YR_GRP","PAT_GENDER_CD","PAT_ETHNICITY"))

# Merge patient information with episode data
d_epi_pat = merge (episode, d_patient, by = c("PATIENT_ID"), all.x = TRUE)



### CREATE ADDITIONAL COVARIATES

# Generate episode start year
d_epi_pat$start_year = year(d_epi_pat$episode.start)

# Rough age when starting episode
d_epi_pat$age = d_epi_pat$start_year - d_epi_pat$PAT_BRTH_YR_NBR

# Restrict the sample to patients >=12 years old; 
# Episodes started between 2006 and 2020;
# Exclude missing ethnicity information
epi_sub = d_epi_pat[age>=12 &  # removed 6,353 episodes                                                 
                      start_year>=2006 & start_year<=2020 & # removed additional 239,038 episodes
                      PAT_ETHNICITY!="UNKNOWN" & PAT_ETHNICITY!="UNSPECIFIED",] # removed 1,788,359
# 866,904 episodes left

# Indicator for episodes with at least 180 days
epi_sub$flag180 = ifelse(epi_sub$episode.duration>=180, 1, 0)

# Race/ethnicity categories

# For later use, set reference level as WHITE
epi_sub$PAT_ETHNICITY = factor(epi_sub$PAT_ETHNICITY, 
                               levels = c("WHITE", "BLACK", "HISPANIC","ASIAN - OTHER", "UNKNOWN", "UNSPECIFIED"))

# Re-categorize the groups as POC
epi_sub$Ethnicity_POC = ifelse(epi_sub$PAT_ETHNICITY == "BLACK" | 
                                 epi_sub$PAT_ETHNICITY == "HISPANIC" |
                                   epi_sub$PAT_ETHNICITY == "ASIAN - OTHER", "POC","White")

# Re-categorize age groups
epi_sub$age_cat = ifelse(epi_sub$age<35, "12-34",
                                 ifelse(epi_sub$age>=35 & epi_sub$age<55,"35-54","55-85"))

# Get geographic info, channel, pay type info
# Read in Rx data filtering by the buprenorphine products

filenum_rx = c("2002_2013",seq(2014, 2021, 1))
datanames_rx = paste("FACT_RX_", filenum_rx, sep='')

for(i in 1:length(datanames_rx))
{
  assign (
    datanames_rx[i], 
    fread(file = paste("\\\\rfawin.partners.org\\mgh-itafisma\\IQVIA\\Rx_data\\", datanames_rx[i], sep=""),
          select = c("SVC_DT", "PATIENT_ID","PRODUCT_ID","PAT_ZIP3", "CHNL_CD","PAY_TYP_DESC"), quote="")
    [PRODUCT_ID %in% list_bup_PRODUCT_ID]
  )
gc()
} 

# 

FACT_RX_2002_2021 = rbind (FACT_RX_2002_2013, FACT_RX_2014, FACT_RX_2015, 
                           FACT_RX_2016, FACT_RX_2017, FACT_RX_2018, 
                           FACT_RX_2019, FACT_RX_2020, FACT_RX_2021)

#fwrite(FACT_RX_2002_2021, file="C:\\Users\\hd820\\OneDrive - Mass General Brigham\\Data Repository\\IQVIA_analysis\\[P1] MOUD\\Buprenorphine episode\\Data\\2022 Add Rx Variables\\FACT_RX_2002_2021_PAY.csv")

list_patient = unique(epi_sub$PATIENT_ID)

CNHL = fread("C:\\Users\\hd820\\OneDrive - Mass General Brigham\\Data Repository\\IQVIA_analysis\\[P1] MOUD\\Buprenorphine episode\\Data\\2022 Add Rx Variables\\FACT_RX_2002_2021_CHNL.csv",
             select=c("PATIENT_ID","SVC_DT","CHNL_CD"))[PATIENT_ID %in% list_patient]
PAY = fread("C:\\Users\\hd820\\OneDrive - Mass General Brigham\\Data Repository\\IQVIA_analysis\\[P1] MOUD\\Buprenorphine episode\\Data\\2022 Add Rx Variables\\FACT_RX_2002_2021_PAY.csv",
            select=c("PATIENT_ID","SVC_DT","PAY_TYP_DESC"))[PATIENT_ID %in% list_patient]
ZIP = fread("C:\\Users\\hd820\\OneDrive - Mass General Brigham\\Data Repository\\IQVIA_analysis\\[P1] MOUD\\Buprenorphine episode\\Data\\2022 Add Rx Variables\\FACT_RX_2002_2021_ZIP.csv",
            select=c("PATIENT_ID","SVC_DT","PAT_ZIP3"))[PATIENT_ID %in% list_patient]

CNHL = CNHL[!duplicated(CNHL)]
PAY = PAY[!duplicated(PAY)]
ZIP = ZIP[!duplicated(ZIP)]

CNHL$episode.start = format(ymd(CNHL$SVC_DT), "%Y-%m-%d")
PAY$episode.start = format(ymd(PAY$SVC_DT), "%Y-%m-%d")
ZIP$episode.start = format(ymd(ZIP$SVC_DT), "%Y-%m-%d")

CNHL = CNHL[,-c("SVC_DT")]
PAY = PAY[,-c("SVC_DT")]
ZIP = ZIP[,-c("SVC_DT")]

epi_sub$episode.start = format(ymd(epi_sub$episode.start), "%Y-%m-%d")

additional_vars1 = merge(epi_sub, CNHL, by=c("PATIENT_ID","episode.start"),all.x = TRUE)
additional_vars2 = merge(additional_vars1, PAY, by=c("PATIENT_ID","episode.start"),all.x = TRUE)
additional_vars3 = merge(additional_vars2, ZIP, by=c("PATIENT_ID","episode.start"),all.x = TRUE)

# Just keep the first record for description purpose
dat_table = additional_vars3 %>% group_by(PATIENT_ID,episode.start) %>%
  arrange(PATIENT_ID, episode.start) %>%
  filter(row_number()==1)

# Read in zip code with state info
zipstateall = fread("C:\\Users\\hd820\\OneDrive - Mass General Brigham\\Data Repository\\IQVIA_analysis\\[P1] MOUD\\Buprenorphine episode\\Data\\Zip3 State.txt")
# Add leading 0s
zipstateall$PAT_ZIP3 = str_pad(zipstateall$ZIP3, 3, pad = "0")
zipstateall=zipstateall[,c("state","PAT_ZIP3")]

# Read in state label, division, and region information
dat_region = fread("C:\\Users\\hd820\\OneDrive - Mass General Brigham\\Data Repository\\IQVIA_analysis\\[P1] MOUD\\Buprenorphine episode\\Data\\State label.csv")

# Combine the state info 
dat_table2 = merge(dat_table, zipstateall, by="PAT_ZIP3", all.x=TRUE)
dat_table3 = merge(dat_table2,dat_region, by="state", all.x=TRUE)


################################################################################

# DESCRIPTIVE STATISTICS


# Create a variable list 
listVars = c("age_cat","PAT_GENDER_CD","flag180","start_year","Region","CHNL_CD","PAY_TYP_DESC")

#Define categorical variables
catVars = c("Ethnicity_POC","age_cat","PAT_GENDER_CD","flag180","start_year","Region","CHNL_CD","PAY_TYP_DESC")

#Total Population
table1 = CreateTableOne(vars = listVars, data = dat_table3, factorVars = catVars)
table1

# Stratified by Program
table1_str = CreateTableOne(listVars, dat_table3, catVars, strata = c("Ethnicity_POC"))
table1_str

# Save the results
table1_out = print(table1, exact = "stage", quote = FALSE, noSpaces = TRUE, printToggle = FALSE)
write.csv(table1_out, file = "C:\\Users\\hd820\\OneDrive - Mass General Brigham\\Data Repository\\IQVIA_analysis\\[P1] MOUD\\Buprenorphine episode\\Result\\Duration by demographics\\table1_Aug2.csv")

table1_str_out = print(table1_str, exact = "stage", quote = FALSE, noSpaces = TRUE, printToggle = FALSE)
write.csv(table1_str_out, file = "C:\\Users\\hd820\\OneDrive - Mass General Brigham\\Data Repository\\IQVIA_analysis\\[P1] MOUD\\Buprenorphine episode\\Result\\Duration by demographics\\table1_str_Aug2.csv")


################################################################################

### CALCULATE MEDIAN DURATION FOR FIGURE 1A

# Median duration by ethnicity
duration_eth_median = aggregate(x=epi_sub$episode.duration,
                                  by=list(epi_sub$start_year,epi_sub$PAT_ETHNICITY),
                                  FUN=function(x) c(Median=median(x)))
colnames(duration_eth_median) = c("Year","Ethnicity","Median")

one.way = aov(Median ~ Ethnicity, data = duration_eth_median)
summary(one.way)


# Overall median duration
duration_median = aggregate(x=epi_sub$episode.duration,
                           by=list(epi_sub$start_year),
                           FUN=function(x) c(Median=median(x)))
colnames(duration_median) = c("Year", "Median")
duration_median$Ethnicity="Aggregated"

# Median duration for POC
duration_POC_median = aggregate(x=epi_sub$episode.duration,
                         by=list(epi_sub$start_year,epi_sub$Ethnicity_POC),
                         FUN=function(x) c(Median=median(x)))
colnames(duration_POC_median) = c("Year","Ethnicity","Median")

# Only keep the POC rows
duration_POC_median = duration_POC_median[duration_POC_median$Ethnicity=="POC",]

# Combine all the calculation results
ethnicity_combine = rbind(duration_eth_median, duration_median, duration_POC_median)
ethnicity_combine$Ethnicity = factor(ethnicity_combine$Ethnicity,
                                     levels = c("Aggregated", "WHITE", "POC", "BLACK", "HISPANIC", "ASIAN - OTHER"))

table(ethnicity_combine$Ethnicity)

# Remove the first two years for Asian-other due to small sample
ethnicity_combine_rev = ethnicity_combine[-c(46,47),]
table(ethnicity_combine_rev$Ethnicity)


### CALCULATE % AT LEAST 180 DAYS AND MAKE FIGURE 1B

# % >180 days by ethnicity
above180_ethnicity = aggregate(x=epi_sub$flag180,
                               by=list(epi_sub$start_year,epi_sub$PAT_ETHNICITY),
                               FUN=function(x) c(Percent=sum(x)/length(x)*100))
colnames(above180_ethnicity) = c("Year","Ethnicity","Percent")

# Overall %
percentall = aggregate(x=epi_sub$flag180,
                       by=list(epi_sub$start_year),
                       FUN=function(x) c(Percent=sum(x)/length(x)*100))
colnames(percentall) = c("Year", "Percent")
percentall$Ethnicity="Aggregated"

# POC %
percent_POC = aggregate(x=epi_sub$flag180,
                        by=list(epi_sub$start_year,epi_sub$Ethnicity_POC),
                        FUN=function(x) c(Percent=sum(x)/length(x)*100))
colnames(percent_POC) = c("Year","Ethnicity","Percent")

# Only keep the POC rows
percent_POC = percent_POC[percent_POC$Ethnicity=="POC",]

# Combine all the calculation results
per_ethnicity_com = rbind(above180_ethnicity, percentall, percent_POC)
per_ethnicity_com$Ethnicity = factor(per_ethnicity_com$Ethnicity,
                                     levels = c("Aggregated", "WHITE", "POC","BLACK", "HISPANIC", "ASIAN - OTHER"))

table(per_ethnicity_com$Ethnicity)

# Remove the first two years for Asian-other due to small sample
per_ethnicity_com_rev = per_ethnicity_com[-c(46,47),]
summary(per_ethnicity_com_rev$Percent)
table(per_ethnicity_com_rev$Ethnicity)


################################################################################

### MAKE FIGURE 1A
ethnicity_plot1 = 
  ggplot(data = ethnicity_combine_rev, aes(x= Year, y = Median, group = Ethnicity, color = Ethnicity))+
  scale_y_continuous(name="Median episode duration (days)", limits=c(30, 60), breaks=seq(30,60,5))+
  scale_x_continuous(breaks=seq(2006,2020,2), limits=c(2006, 2021))+
  geom_smooth(aes(y = Median, group = Ethnicity, color = Ethnicity), se=FALSE,formula = y~x,
              method = "loess", size=c(rep(2,times=240),rep(1.3,times=240)),  
              linetype=c(rep("solid",times=240),rep("dashed",times=240)))+
  geom_point(data=ethnicity_combine_rev[ethnicity_combine_rev$Ethnicity=="Aggregated"|
                                          ethnicity_combine_rev$Ethnicity=="POC"|
                                          ethnicity_combine_rev$Ethnicity=="WHITE",],size=1.5) +
  scale_colour_manual(name = "", values = c("#999999", "#F46D43",  "#313695", 
                                            "#08306B", "#08519C","#4292C6")) +
  ggtitle("(A)")+
  theme(plot.margin = margin(1,4,1,1, "cm"),
        legend.position="none",
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        panel.background = element_blank(), 
        axis.title = element_text(size=20, face="bold"),
        axis.title.x = element_text(vjust=-2),
        axis.title.y = element_text(vjust=4),
        axis.text = element_text(size=20),
        axis.line = element_line(colour = "black"),
        legend.text = element_text(size=20),
        legend.title = element_text(size=20),
        plot.title = element_text(size = 22, face="bold"),
        legend.key.width = unit(2,"cm"),
        legend.key=element_blank())+
  annotate("text",x=2020.2,y=53,label="White", size=6.5, hjust=0, fontface=2,colour="#F46D43")+
  annotate("text",x=2020.2,y=50,label="Aggregated", size=6.5, hjust=0, fontface=2,colour='#999999')+
  annotate("text",x=2020.2,y=39.2,label="Racial and ethnic", size=6.5, hjust=0, fontface=2, colour="#313695")+
  annotate("text",x=2020.2,y=38.2,label="minorities", size=6.5, hjust=0, fontface=2, colour="#313695")+
  annotate("text",x=2020.2,y=41.5,label="Black", size=6, hjust=0,colour="#08306B")+
  annotate("text",x=2020.2,y=35.6,label="Hispanic", size=6, hjust=0, colour="#08519C")+
  annotate("text",x=2020.2,y=43.6,label="Other", size=6, hjust=0,colour="#4292C6")+
  coord_cartesian(xlim=c(2006,2021),ylim=c(33.5,60),clip="off")

### MAKE FIGURE 1B
ethnicity_plot2=
  ggplot(data = per_ethnicity_com_rev, aes(x= Year, y = Percent, group = Ethnicity, color = Ethnicity))+
  scale_y_continuous(name="% episodes with at least 180 days", limits=c(18, 30), breaks=seq(20,30,1))+
  scale_x_continuous(breaks=seq(2006,2021,2), limits=c(2006, 2021))+
  geom_smooth(aes(y = Percent, group = Ethnicity, color = Ethnicity), se=FALSE,formula = y~x,
              method = "loess", size=c(rep(2,times=240),rep(1.3,times=240)),  
              linetype=c(rep("solid",times=240),rep("dashed",times=240)))+
  geom_point(data=per_ethnicity_com_rev[per_ethnicity_com_rev$Ethnicity=="Aggregated"|
                                          per_ethnicity_com_rev$Ethnicity=="POC"|
                                          per_ethnicity_com_rev$Ethnicity=="WHITE",],size=1.5) +
  scale_colour_manual(name = "", values = c("#999999", "#F46D43",  "#313695", 
                                            "#08306B", "#08519C","#4292C6")) +
  guides(color = guide_legend(override.aes = list(linetype = c("solid","solid","solid","dashed", "dashed","dashed")),nrow=1)) +
  ggtitle("(B)")+
  theme(plot.margin = margin(1,4,1,1, "cm"),
        legend.position="none",
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        panel.background = element_blank(), 
        axis.title = element_text(size=20, face="bold"),
        axis.title.x = element_text(vjust=-2),
        axis.title.y = element_text(vjust=4),
        axis.text = element_text(size=20),
        axis.line = element_line(colour = "black"),
        legend.text = element_text(size=20),
        legend.title = element_text(size=20),
        plot.title = element_text(size = 22, face="bold"),
        legend.key.width = unit(2,"cm"),
        legend.key=element_blank())+
  annotate("text",x=2020.2,y=27,label="White", size=6.5, hjust=0, fontface=2,colour="#F46D43")+
  annotate("text",x=2020.2,y=26.3,label="Aggregated", size=6.5, hjust=0, fontface=2,colour='#999999')+
  annotate("text",x=2020.2,y=23.2,label="Racial and ethnic", size=6.5, hjust=0, fontface=2, colour="#313695")+
  annotate("text",x=2020.2,y=22.8,label="minorities", size=6.5, hjust=0, fontface=2, colour="#313695")+
  annotate("text",x=2020.2,y=23.7,label="Black", size=6, hjust=0,colour="#08306B")+
  annotate("text",x=2020.2,y=22.3,label="Hispanic", size=6, hjust=0, colour="#08519C")+
  annotate("text",x=2020.2,y=24.9,label="Other", size=6, hjust=0,colour="#4292C6")+
  coord_cartesian(xlim=c(2006,2021),ylim=c(19.5,30),clip="off")


plotcombine=ggarrange(ethnicity_plot1, ethnicity_plot2, ncol = 2, nrow = 1) 

ggsave(file="C:\\Users\\hd820\\OneDrive - Mass General Brigham\\Data Repository\\IQVIA_analysis\\[P1] MOUD\\Buprenorphine episode\\Result\\Duration by demographics\\Figure1_expand y-axis.svg",
       plot=plotcombine, width = 21.6535, height = 9.84252)



### MAKE A VERSION OF THE FIGURE THAT Y-AXIS STARTING FROM 0
### MAKE FIGURE 1A

ethnicity_plot1 = 
  ggplot(data = ethnicity_combine_rev, aes(x= Year, y = Median, group = Ethnicity, color = Ethnicity))+
  scale_y_continuous(name="Median episode duration (days)", limits=c(0, 60), breaks=seq(0,60,5))+
  scale_x_continuous(breaks=seq(2006,2020,2), limits=c(2006, 2021))+
  geom_smooth(aes(y = Median, group = Ethnicity, color = Ethnicity), se=FALSE,formula = y~x,
              method = "loess", size=c(rep(2,times=240),rep(1.3,times=240)),  
              linetype=c(rep("solid",times=240),rep("dashed",times=240)))+
  geom_point(data=ethnicity_combine_rev[ethnicity_combine_rev$Ethnicity=="Aggregated"|
                                          ethnicity_combine_rev$Ethnicity=="POC"|
                                          ethnicity_combine_rev$Ethnicity=="WHITE",],size=1.5) +
  scale_colour_manual(name = "", values = c("#999999", "#F46D43",  "#313695", 
                                            "#08306B", "#08519C","#4292C6")) +
  ggtitle("(A)")+
  theme(plot.margin = margin(1,4,1,1, "cm"),
        legend.position="none",
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        panel.background = element_blank(), 
        axis.title = element_text(size=20, face="bold"),
        axis.title.x = element_text(vjust=-2),
        axis.title.y = element_text(vjust=4),
        axis.text = element_text(size=20),
        axis.line = element_line(colour = "black"),
        legend.text = element_text(size=20),
        legend.title = element_text(size=20),
        plot.title = element_text(size = 22, face="bold"),
        legend.key.width = unit(2,"cm"),
        legend.key=element_blank())+
  annotate("text",x=2020.2,y=53,label="White", size=6.5, hjust=0, fontface=2,colour="#F46D43")+
  annotate("text",x=2020.2,y=50,label="Aggregated", size=6.5, hjust=0, fontface=2,colour='#999999')+
  annotate("text",x=2020.2,y=39.2,label="Racial and ethnic", size=6.5, hjust=0, fontface=2, colour="#313695")+
  annotate("text",x=2020.2,y=37.2,label="minorities", size=6.5, hjust=0, fontface=2, colour="#313695")+
  annotate("text",x=2020.2,y=42.2,label="Black", size=6, hjust=0,colour="#08306B")+
  annotate("text",x=2020.2,y=34.6,label="Hispanic", size=6, hjust=0, colour="#08519C")+
  annotate("text",x=2020.2,y=45,label="Other", size=6, hjust=0,colour="#4292C6")+
  coord_cartesian(xlim=c(2006,2021),ylim=c(0,60),clip="off")

### MAKE FIGURE 1B

ethnicity_plot2=
  ggplot(data = per_ethnicity_com_rev, aes(x= Year, y = Percent, group = Ethnicity, color = Ethnicity))+
  scale_y_continuous(name="% episodes with at least 180 days", limits=c(0, 28), breaks=seq(0,28,2))+
  scale_x_continuous(breaks=seq(2006,2021,2), limits=c(2006, 2021))+
  geom_smooth(aes(y = Percent, group = Ethnicity, color = Ethnicity), se=FALSE,formula = y~x,
              method = "loess", size=c(rep(2,times=240),rep(1.3,times=240)),  
              linetype=c(rep("solid",times=240),rep("dashed",times=240)))+
  geom_point(data=per_ethnicity_com_rev[per_ethnicity_com_rev$Ethnicity=="Aggregated"|
                                          per_ethnicity_com_rev$Ethnicity=="POC"|
                                          per_ethnicity_com_rev$Ethnicity=="WHITE",],size=1.5) +
  scale_colour_manual(name = "", values = c("#999999", "#F46D43",  "#313695", 
                                            "#08306B", "#08519C","#4292C6")) +
  guides(color = guide_legend(override.aes = list(linetype = c("solid","solid","solid","dashed", "dashed","dashed")),nrow=1)) +
  ggtitle("(B)")+
  theme(plot.margin = margin(1,4,1,1, "cm"),
        legend.position="none",
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        panel.background = element_blank(), 
        axis.title = element_text(size=20, face="bold"),
        axis.title.x = element_text(vjust=-2),
        axis.title.y = element_text(vjust=4),
        axis.text = element_text(size=20),
        axis.line = element_line(colour = "black"),
        legend.text = element_text(size=20),
        legend.title = element_text(size=20),
        plot.title = element_text(size = 22, face="bold"),
        legend.key.width = unit(2,"cm"),
        legend.key=element_blank())+
  annotate("text",x=2020.2,y=27.5,label="White", size=6.5, hjust=0, fontface=2,colour="#F46D43")+
  annotate("text",x=2020.2,y=26.5,label="Aggregated", size=6.5, hjust=0, fontface=2,colour='#999999')+
  annotate("text",x=2020.2,y=23.2,label="Racial and ethnic", size=6.5, hjust=0, fontface=2, colour="#313695")+
  annotate("text",x=2020.2,y=22.3,label="minorities", size=6.5, hjust=0, fontface=2, colour="#313695")+
  annotate("text",x=2020.2,y=24.3,label="Black", size=6, hjust=0,colour="#08306B")+
  annotate("text",x=2020.2,y=21.3,label="Hispanic", size=6, hjust=0, colour="#08519C")+
  annotate("text",x=2020.2,y=25.3,label="Other", size=6, hjust=0,colour="#4292C6")+
  coord_cartesian(xlim=c(2006,2021),ylim=c(0,28),clip="off")


plotcombine=ggarrange(ethnicity_plot1, ethnicity_plot2, ncol = 2, nrow = 1) 

ggsave(file="C:\\Users\\hd820\\OneDrive - Mass General Brigham\\Data Repository\\IQVIA_analysis\\[P1] MOUD\\Buprenorphine episode\\Result\\Duration by demographics\\Figure1_y-axis from 0.svg",
       plot=plotcombine, width = 21.6535, height = 9.84252)



# Save the data for figure 1
smooth1=ggplot_build(ethnicity_plot1)$data[[1]]
smooth2=ggplot_build(ethnicity_plot2)$data[[1]]
fwrite(smooth1, "C:\\Users\\hd820\\OneDrive - Mass General Brigham\\Data Repository\\IQVIA analysis\\[P1] MOUD\\Buprenorphine episode\\Data\\Racial disparities_Figure 1(A) smoothline data.csv")
fwrite(smooth2, "C:\\Users\\hd820\\OneDrive - Mass General Brigham\\Data Repository\\IQVIA analysis\\[P1] MOUD\\Buprenorphine episode\\Data\\Racial disparities_Figure 1(B) smoothline data.csv")

fwrite(ethnicity_combine, "C:\\Users\\hd820\\OneDrive - Mass General Brigham\\Data Repository\\IQVIA analysis\\[P1] MOUD\\Buprenorphine episode\\Data\\Racial disparities_Figure 1(A) observed data.csv")
fwrite(per_ethnicity_com, "C:\\Users\\hd820\\OneDrive - Mass General Brigham\\Data Repository\\IQVIA analysis\\[P1] MOUD\\Buprenorphine episode\\Data\\Racial disparities_Figure 1(B) observed data.csv")


################################################################################


### DESCRIPTIVE STATISTICS

length(unique(epi_sub$PATIENT_ID))
# 240,923 patients

nrow(epi_sub)
# 866,904 episodes

# Get the list of patients
list_patient=unique(epi_sub$PATIENT_ID)

# Get RX data for these patients
RX_pat = d_rx_bup_rev[PATIENT_ID %in% list_patient]
RX_pat = RX_pat[,c("PATIENT_ID", "SVC_DT_date","DAYS_SUPPLY_CNT")]

setorder(epi_sub, PATIENT_ID, episode.ID)

# Earliest and last episode for each patients
first_epi = epi_sub %>% group_by(PATIENT_ID) %>% arrange(PATIENT_ID) %>% filter(row_number()==1)
first_epi = first_epi[,c("PATIENT_ID","episode.start")]

last_epi = epi_sub %>% group_by(PATIENT_ID) %>% arrange(PATIENT_ID) %>% filter(row_number()==n())
last_epi = last_epi[,c("PATIENT_ID", "episode.end")]

periodcut=merge(first_epi, last_epi)

# Merge with RX data
Rx_rev = merge(RX_pat, periodcut, all.x=TRUE)

Rx_rev$rx_date = format(mdy(Rx_rev$SVC_DT_date), "%Y-%m-%d")

Rx_rev$flag = ifelse(Rx_rev$rx_date<Rx_rev$episode.start,1,0)
Rx_rev$flag2 = ifelse(Rx_rev$rx_date>Rx_rev$episode.end,1,0)

Rx_included = Rx_rev[flag==0 & flag2==0,c("PATIENT_ID","rx_date","DAYS_SUPPLY_CNT")]
nrow(Rx_included)
# 11,250,354 Rx records

summary(Rx_included$DAYS_SUPPLY_CNT)

# Check median number of Rxs per episode
episodeinfo=epi_sub[,c("PATIENT_ID","episode.ID","episode.start","episode.end")]
#866,904

Rx_episode = merge(Rx_included, episodeinfo, allow.cartesian=TRUE)

Rx_episode$flag = ifelse(Rx_episode$rx_date>=Rx_episode$episode.start,1,0)
Rx_episode$flag2 = ifelse(Rx_episode$rx_date<=Rx_episode$episode.end,1,0)

table(Rx_episode$flag, Rx_episode$flag2)

Rx_episode=Rx_episode[flag==1 & flag2==1,]

setorder(Rx_episode, PATIENT_ID, rx_date)

# Count number per episode
countepi = Rx_episode %>% dplyr::count(PATIENT_ID, episode.ID)
summary(countepi$n)


################################################################################
################################################################################
################################################################################

### SUPPLEMENTS

################################################################################
# Use 30 days as the gap

# Read in episode data

episode30=fread("C:\\Users\\hd820\\OneDrive - Mass General Brigham\\Data Repository\\IQVIA_analysis\\[P1] MOUD\\Buprenorphine episode\\Result\\Varying gaps\\Bup_episode_30_21Jul2022.csv")
# 2,140,498 episodes

# Sort episode data
setorder(episode30,PATIENT_ID, episode.ID)

# Read in patient data
d_patient = fread(file = "\\\\rfawin.partners.org\\mgh-itafisma\\IQVIA\\Patient.gz",
                  select = c("PATIENT_ID","PAT_BRTH_YR_NBR","PAT_BRTH_YR_GRP","PAT_GENDER_CD","PAT_ETHNICITY"))

# Merge patient information with episode data
d_epi_pat30 = merge (episode30, d_patient, by = c("PATIENT_ID"), all.x = TRUE)

# Generate episode start year
d_epi_pat30$start_year = year(d_epi_pat30$episode.start)

# Rough age when starting episode
d_epi_pat30$age = d_epi_pat30$start_year - d_epi_pat30$PAT_BRTH_YR_NBR

# Restrict the sample to patients >=12 years old; 
# Episodes started between 2006 and 2020;
# Exclude missing ethnicity information
epi_sub30 = d_epi_pat30[age>=12 &                                                   
                          start_year>=2006 & start_year<=2020 & 
                          PAT_ETHNICITY!="UNKNOWN" & PAT_ETHNICITY!="UNSPECIFIED",] 
# 607,718 episodes left

# Indicator for episodes with at least 180 days
epi_sub30$flag180 = ifelse(epi_sub30$episode.duration>=180, 1, 0)

# Race/ethnicity categories
# For later use, set reference level as WHITE
epi_sub30$PAT_ETHNICITY = factor(epi_sub30$PAT_ETHNICITY, 
                                 levels = c("WHITE", "BLACK", "HISPANIC","ASIAN - OTHER", "UNKNOWN", "UNSPECIFIED"))

# Re-categorize the groups as POC
epi_sub30$Ethnicity_POC = ifelse(epi_sub30$PAT_ETHNICITY == "BLACK" | 
                                   epi_sub30$PAT_ETHNICITY == "HISPANIC" |
                                   epi_sub30$PAT_ETHNICITY == "ASIAN - OTHER", "POC","White")


### CALCULATE MEDIAN DURATION AND MAKE FIGURE 

# Median duration by ethnicity
duration_eth_median30 = aggregate(x=epi_sub30$episode.duration,
                                  by=list(epi_sub30$start_year,epi_sub30$PAT_ETHNICITY),
                                  FUN=function(x) c(Median=median(x)))
colnames(duration_eth_median30) = c("Year","Ethnicity","Median")

# Overall median duration
duration_median30 = aggregate(x=epi_sub30$episode.duration,
                              by=list(epi_sub30$start_year),
                              FUN=function(x) c(Median=median(x)))
colnames(duration_median30) = c("Year", "Median")
duration_median30$Ethnicity="Aggregated"

# Median duration for POC
duration_POC_median30 = aggregate(x=epi_sub30$episode.duration,
                                  by=list(epi_sub30$start_year,epi_sub30$Ethnicity_POC),
                                  FUN=function(x) c(Median=median(x)))
colnames(duration_POC_median30) = c("Year","Ethnicity","Median")

# Only keep the POC rows
duration_POC_median30 = duration_POC_median30[duration_POC_median30$Ethnicity=="POC",]

# Combine all the calculation results
ethnicity_combine30 = rbind(duration_eth_median30, duration_median30, duration_POC_median30)
ethnicity_combine30$Ethnicity = factor(ethnicity_combine30$Ethnicity,
                                       levels = c("Aggregated", "WHITE", "POC", "BLACK", "HISPANIC", "ASIAN - OTHER"))

table(ethnicity_combine30$Ethnicity)

ethnicity_combine30_rev = ethnicity_combine30[-c(46,47),]

### MAKE FIGURE


ethnicity_plot1_30 = 
  ggplot(data = ethnicity_combine30_rev, aes(x= Year, y = Median, group = Ethnicity, color = Ethnicity))+
  scale_y_continuous(name="Median episode duration (days)", limits=c(59, 95), breaks=seq(60,95,5))+
  scale_x_continuous(breaks=seq(2006,2020,2), limits=c(2006, 2021))+
  geom_smooth(aes(y = Median, group = Ethnicity, color = Ethnicity), se=FALSE,formula = y~x,
              method = "loess", size=c(rep(2,times=240),rep(1.3,times=240)),  
              linetype=c(rep("solid",times=240),rep("dashed",times=240)))+
  geom_point(data=ethnicity_combine30_rev[ethnicity_combine30_rev$Ethnicity=="Aggregated"|
                                            ethnicity_combine30_rev$Ethnicity=="POC"|
                                            ethnicity_combine30_rev$Ethnicity=="WHITE",],size=1.5) +
  scale_colour_manual(name = "", values = c("#999999", "#F46D43",  "#313695", 
                                            "#08306B", "#08519C","#4292C6")) +
  ggtitle("(A) Allowable gap = 30 days")+
  theme(plot.margin = margin(1,4,1,1, "cm"),
        legend.position="none",
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        panel.background = element_blank(), 
        axis.title = element_text(size=20, face="bold"),
        axis.title.x = element_text(vjust=-2),
        axis.title.y = element_text(vjust=4),
        axis.text = element_text(size=20),
        axis.line = element_line(colour = "black"),
        legend.text = element_text(size=20),
        legend.title = element_text(size=20),
        plot.title = element_text(size = 22, face="bold"),
        legend.key.width = unit(2,"cm"),
        legend.key=element_blank())+
  annotate("text",x=2020.2,y=85,label="White", size=6.5, hjust=0, fontface=2,colour="#F46D43")+
  annotate("text",x=2020.2,y=80,label="Aggregated", size=6.5, hjust=0, fontface=2,colour='#999999')+
  annotate("text",x=2020.2,y=61.5,label="Racial and ethnic", size=6.5, hjust=0, fontface=2, colour="#313695")+
  annotate("text",x=2020.2,y=60.5,label="minorities", size=6.5, hjust=0, fontface=2, colour="#313695")+
  annotate("text",x=2020.2,y=63,label="Black", size=6, hjust=0,colour="#08306B")+
  annotate("text",x=2020.2,y=59,label="Hispanic", size=6, hjust=0, colour="#08519C")+
  annotate("text",x=2020.2,y=72,label="Other", size=6, hjust=0,colour="#4292C6")+
  coord_cartesian(xlim=c(2006,2021),ylim=c(59,95),clip="off")


### CALCULATE % AT LEAST 180 DAYS AND MAKE FIGURE

# % >180 days by ethnicity
above180_ethnicity30 = aggregate(x=epi_sub30$flag180,
                                 by=list(epi_sub30$start_year,epi_sub30$PAT_ETHNICITY),
                                 FUN=function(x) c(Percent=sum(x)/length(x)*100))
colnames(above180_ethnicity30) = c("Year","Ethnicity","Percent")

# Overall %
percentall30 = aggregate(x=epi_sub30$flag180,
                         by=list(epi_sub30$start_year),
                         FUN=function(x) c(Percent=sum(x)/length(x)*100))
colnames(percentall30) = c("Year", "Percent")
percentall30$Ethnicity="Aggregated"

# POC %
percent_POC30 = aggregate(x=epi_sub30$flag180,
                          by=list(epi_sub30$start_year,epi_sub30$Ethnicity_POC),
                          FUN=function(x) c(Percent=sum(x)/length(x)*100))
colnames(percent_POC30) = c("Year","Ethnicity","Percent")

# Only keep the POC rows
percent_POC30 = percent_POC30[percent_POC30$Ethnicity=="POC",]

# Combine all the calculation results
per_ethnicity_com30 = rbind(above180_ethnicity30, percentall30, percent_POC30)
per_ethnicity_com30$Ethnicity = factor(per_ethnicity_com30$Ethnicity,
                                       levels = c("Aggregated", "WHITE", "POC","BLACK", "HISPANIC", "ASIAN - OTHER"))

per_ethnicity_com30_rev = per_ethnicity_com30[-c(46,47),]
table(per_ethnicity_com30_rev$Ethnicity)


### MAKE FIGURE


ethnicity_plot2_30=
  ggplot(data = per_ethnicity_com30_rev, aes(x= Year, y = Percent, group = Ethnicity, color = Ethnicity))+
  scale_y_continuous(name="% episodes with at least 180 days", limits=c(26, 38), breaks=seq(26,38,1))+
  scale_x_continuous(breaks=seq(2006,2021,2), limits=c(2006, 2021))+
  geom_smooth(aes(y = Percent, group = Ethnicity, color = Ethnicity), se=FALSE,formula = y~x,
              method = "loess", size=c(rep(2,times=240),rep(1.3,times=240)),  
              linetype=c(rep("solid",times=240),rep("dashed",times=240)))+
  geom_point(data=per_ethnicity_com30_rev[per_ethnicity_com30_rev$Ethnicity=="Aggregated"|
                                            per_ethnicity_com30_rev$Ethnicity=="POC"|
                                            per_ethnicity_com30_rev$Ethnicity=="WHITE",],size=1.5) +
  scale_colour_manual(name = "", values = c("#999999", "#F46D43",  "#313695", 
                                            "#08306B", "#08519C","#4292C6")) +
  guides(color = guide_legend(override.aes = list(linetype = c("solid","solid","solid","dashed", "dashed","dashed")),nrow=1)) +
  ggtitle("(B) Allowable gap = 30 days")+
  theme(plot.margin = margin(1,4,1,1, "cm"),
        legend.position="none",
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        panel.background = element_blank(), 
        axis.title = element_text(size=20, face="bold"),
        axis.title.x = element_text(vjust=-2),
        axis.title.y = element_text(vjust=4),
        axis.text = element_text(size=20),
        axis.line = element_line(colour = "black"),
        legend.text = element_text(size=20),
        legend.title = element_text(size=20),
        plot.title = element_text(size = 22, face="bold"),
        legend.key.width = unit(2,"cm"),
        legend.key=element_blank())+
  annotate("text",x=2020.2,y=36.5,label="White", size=6.5, hjust=0, fontface=2,colour="#F46D43")+
  annotate("text",x=2020.2,y=35.5,label="Aggregated", size=6.5, hjust=0, fontface=2,colour='#999999')+
  annotate("text",x=2020.2,y=31.8,label="Racial and ethnic", size=6.5, hjust=0, fontface=2, colour="#313695")+
  annotate("text",x=2020.2,y=31.5,label="minorities", size=6.5, hjust=0, fontface=2, colour="#313695")+
  annotate("text",x=2020.2,y=31,label="Black", size=6, hjust=0,colour="#08306B")+
  annotate("text",x=2020.2,y=30.5,label="Hispanic", size=6, hjust=0, colour="#08519C")+
  annotate("text",x=2020.2,y=34.5,label="Other", size=6, hjust=0,colour="#4292C6")+
  coord_cartesian(xlim=c(2006,2021),ylim=c(28,38),clip="off")





################################################################################
# Use 60 days as the gap

# Read in episode data

episode60=fread("C:\\Users\\hd820\\OneDrive - Mass General Brigham\\Data Repository\\IQVIA_analysis\\[P1] MOUD\\Buprenorphine episode\\Result\\Varying gaps\\Bup_episode_60_21Jul2022.csv")
# 1,744,867 episodes

# Sort episode data
setorder(episode60,PATIENT_ID, episode.ID)

# Read in patient data
d_patient = fread(file = "\\\\rfawin.partners.org\\mgh-itafisma\\IQVIA\\Patient.gz",
                  select = c("PATIENT_ID","PAT_BRTH_YR_NBR","PAT_BRTH_YR_GRP","PAT_GENDER_CD","PAT_ETHNICITY"))

# Merge patient information with episode data
d_epi_pat60 = merge (episode60, d_patient, by = c("PATIENT_ID"), all.x = TRUE)

# Generate episode start year
d_epi_pat60$start_year = year(d_epi_pat60$episode.start)

# Rough age when starting episode
d_epi_pat60$age = d_epi_pat60$start_year - d_epi_pat60$PAT_BRTH_YR_NBR

# Restrict the sample to patients >=12 years old; 
# Episodes started between 2006 and 2020;
# Exclude missing ethnicity information
epi_sub60 = d_epi_pat60[age>=12 &                                                   
                      start_year>=2006 & start_year<=2020 & 
                      PAT_ETHNICITY!="UNKNOWN" & PAT_ETHNICITY!="UNSPECIFIED",] 
# 476,847 episodes left

# Indicator for episodes with at least 180 days
epi_sub60$flag180 = ifelse(epi_sub60$episode.duration>=180, 1, 0)

# Race/ethnicity categories
# For later use, set reference level as WHITE
epi_sub60$PAT_ETHNICITY = factor(epi_sub60$PAT_ETHNICITY, 
                               levels = c("WHITE", "BLACK", "HISPANIC","ASIAN - OTHER", "UNKNOWN", "UNSPECIFIED"))

# Re-categorize the groups as POC
epi_sub60$Ethnicity_POC = ifelse(epi_sub60$PAT_ETHNICITY == "BLACK" | 
                                 epi_sub60$PAT_ETHNICITY == "HISPANIC" |
                                 epi_sub60$PAT_ETHNICITY == "ASIAN - OTHER", "POC","White")


### CALCULATE MEDIAN DURATION AND MAKE FIGURE 

# Median duration by ethnicity
duration_eth_median60 = aggregate(x=epi_sub60$episode.duration,
                                by=list(epi_sub60$start_year,epi_sub60$PAT_ETHNICITY),
                                FUN=function(x) c(Median=median(x)))
colnames(duration_eth_median60) = c("Year","Ethnicity","Median")

# Overall median duration
duration_median60 = aggregate(x=epi_sub60$episode.duration,
                            by=list(epi_sub60$start_year),
                            FUN=function(x) c(Median=median(x)))
colnames(duration_median60) = c("Year", "Median")
duration_median60$Ethnicity="Aggregated"

# Median duration for POC
duration_POC_median60 = aggregate(x=epi_sub60$episode.duration,
                                by=list(epi_sub60$start_year,epi_sub60$Ethnicity_POC),
                                FUN=function(x) c(Median=median(x)))
colnames(duration_POC_median60) = c("Year","Ethnicity","Median")

# Only keep the POC rows
duration_POC_median60 = duration_POC_median60[duration_POC_median60$Ethnicity=="POC",]

# Combine all the calculation results
ethnicity_combine60 = rbind(duration_eth_median60, duration_median60, duration_POC_median60)
ethnicity_combine60$Ethnicity = factor(ethnicity_combine60$Ethnicity,
                                     levels = c("Aggregated", "WHITE", "POC", "BLACK", "HISPANIC", "ASIAN - OTHER"))

table(ethnicity_combine60$Ethnicity)


### MAKE FIGURE


ethnicity_plot1_60 = 
  ggplot(data = ethnicity_combine60, aes(x= Year, y = Median, group = Ethnicity, color = Ethnicity))+
  scale_y_continuous(name="Median episode duration (days)", limits=c(85, 176), breaks=seq(85,176,5))+
  scale_x_continuous(breaks=seq(2006,2020,2), limits=c(2006, 2021))+
  geom_smooth(aes(y = Median, group = Ethnicity, color = Ethnicity), se=FALSE,formula = y~x,
              method = "loess", size=c(rep(2,times=240),rep(1.3,times=240)),  
              linetype=c(rep("solid",times=240),rep("dashed",times=240)))+
  geom_point(data=ethnicity_combine60[ethnicity_combine60$Ethnicity=="Aggregated"|
                                        ethnicity_combine60$Ethnicity=="POC"|
                                        ethnicity_combine60$Ethnicity=="WHITE",],size=1.5) +
  scale_colour_manual(name = "", values = c("#999999", "#F46D43",  "#313695", 
                                            "#08306B", "#08519C","#4292C6")) +
  ggtitle("(C) Allowable gap = 60 days")+
  theme(plot.margin = margin(1,4,1,1, "cm"),
        legend.position="none",
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        panel.background = element_blank(), 
        axis.title = element_text(size=20, face="bold"),
        axis.title.x = element_text(vjust=-2),
        axis.title.y = element_text(vjust=4),
        axis.text = element_text(size=20),
        axis.line = element_line(colour = "black"),
        legend.text = element_text(size=20),
        legend.title = element_text(size=20),
        plot.title = element_text(size = 22, face="bold"),
        legend.key.width = unit(2,"cm"),
        legend.key=element_blank())+
  geom_point(aes(x=2008, y=164), colour="white",size=2)+
  geom_point(aes(x=2008, y=162), colour="white",size=2)+
  annotate("text",x=2020.2,y=123,label="White", size=6.5, hjust=0, fontface=2,colour="#F46D43")+
  annotate("text",x=2020.2,y=116,label="Aggregated", size=6.5, hjust=0, fontface=2,colour='#999999')+
  annotate("text",x=2020.2,y=94,label="Racial and ethnic", size=6.5, hjust=0, fontface=2, colour="#313695")+
  annotate("text",x=2020.2,y=92,label="minorities", size=6.5, hjust=0, fontface=2, colour="#313695")+
  annotate("text",x=2020.2,y=89,label="Black", size=6, hjust=0,colour="#08306B")+
  annotate("text",x=2020.2,y=86,label="Hispanic", size=6, hjust=0, colour="#08519C")+
  annotate("text",x=2020.2,y=102,label="Other", size=6, hjust=0,colour="#4292C6")+
  coord_cartesian(xlim=c(2006,2021),ylim=c(85,150),clip="off")


### CALCULATE % AT LEAST 180 DAYS AND MAKE FIGURE

# % >180 days by ethnicity
above180_ethnicity60 = aggregate(x=epi_sub60$flag180,
                               by=list(epi_sub60$start_year,epi_sub60$PAT_ETHNICITY),
                               FUN=function(x) c(Percent=sum(x)/length(x)*100))
colnames(above180_ethnicity60) = c("Year","Ethnicity","Percent")

# Overall %
percentall60 = aggregate(x=epi_sub60$flag180,
                       by=list(epi_sub60$start_year),
                       FUN=function(x) c(Percent=sum(x)/length(x)*100))
colnames(percentall60) = c("Year", "Percent")
percentall60$Ethnicity="Aggregated"

# POC %
percent_POC60 = aggregate(x=epi_sub60$flag180,
                        by=list(epi_sub60$start_year,epi_sub60$Ethnicity_POC),
                        FUN=function(x) c(Percent=sum(x)/length(x)*100))
colnames(percent_POC60) = c("Year","Ethnicity","Percent")

# Only keep the POC rows
percent_POC60 = percent_POC60[percent_POC60$Ethnicity=="POC",]

# Combine all the calculation results
per_ethnicity_com60 = rbind(above180_ethnicity60, percentall60, percent_POC60)
per_ethnicity_com60$Ethnicity = factor(per_ethnicity_com60$Ethnicity,
                                     levels = c("Aggregated", "WHITE", "POC","BLACK", "HISPANIC", "ASIAN - OTHER"))

table(per_ethnicity_com60$Ethnicity)


### MAKE FIGURE


ethnicity_plot2_60=
  ggplot(data = per_ethnicity_com60, aes(x= Year, y = Percent, group = Ethnicity, color = Ethnicity))+
  scale_y_continuous(name="% episodes with at least 180 days", limits=c(35, 50), breaks=seq(35,50,1))+
  scale_x_continuous(breaks=seq(2006,2021,2), limits=c(2006, 2021))+
  geom_smooth(aes(y = Percent, group = Ethnicity, color = Ethnicity), se=FALSE,formula = y~x,
              method = "loess", size=c(rep(2,times=240),rep(1.3,times=240)),  
              linetype=c(rep("solid",times=240),rep("dashed",times=240)))+
  geom_point(data=per_ethnicity_com60[per_ethnicity_com60$Ethnicity=="Aggregated"|
                                        per_ethnicity_com60$Ethnicity=="POC"|
                                        per_ethnicity_com60$Ethnicity=="WHITE",],size=1.5) +
  scale_colour_manual(name = "", values = c("#999999", "#F46D43",  "#313695", 
                                            "#08306B", "#08519C","#4292C6")) +
  guides(color = guide_legend(override.aes = list(linetype = c("solid","solid","solid","dashed", "dashed","dashed")),nrow=1)) +
  ggtitle("(D) Allowable gap = 60 days")+
  theme(plot.margin = margin(1,4,1,1, "cm"),
        legend.position="none",
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        panel.background = element_blank(), 
        axis.title = element_text(size=20, face="bold"),
        axis.title.x = element_text(vjust=-2),
        axis.title.y = element_text(vjust=4),
        axis.text = element_text(size=20),
        axis.line = element_line(colour = "black"),
        legend.text = element_text(size=20),
        legend.title = element_text(size=20),
        plot.title = element_text(size = 22, face="bold"),
        legend.key.width = unit(2,"cm"),
        legend.key=element_blank())+
  geom_point(aes(x=2008, y=48.56726), colour="white",size=2)+
  geom_point(aes(x=2008, y=48.20596), colour="white",size=2)+
  annotate("text",x=2020.2,y=44,label="White", size=6.5, hjust=0, fontface=2,colour="#F46D43")+
  annotate("text",x=2020.2,y=42.8,label="Aggregated", size=6.5, hjust=0, fontface=2,colour='#999999')+
  annotate("text",x=2020.2,y=38.5,label="Racial and ethnic", size=6.5, hjust=0, fontface=2, colour="#313695")+
  annotate("text",x=2020.2,y=38.2,label="minorities", size=6.5, hjust=0, fontface=2, colour="#313695")+
  annotate("text",x=2020.2,y=37.7,label="Black", size=6, hjust=0,colour="#08306B")+
  annotate("text",x=2020.2,y=37.3,label="Hispanic", size=6, hjust=0, colour="#08519C")+
  annotate("text",x=2020.2,y=41.3,label="Other", size=6, hjust=0,colour="#4292C6")+
  coord_cartesian(xlim=c(2006,2021),ylim=c(36.5,47),clip="off")


# Combine and save the figure
png(file="C:\\Users\\hd820\\OneDrive - Mass General Brigham\\Data Repository\\IQVIA_analysis\\[P1] MOUD\\Buprenorphine episode\\Result\\Duration by demographics\\Racial gap30and60_July26.png",
    width = 55, height = 50, units = 'cm', res = 300)
ggarrange(ethnicity_plot1_30, ethnicity_plot2_30,ethnicity_plot1_60, ethnicity_plot2_60, ncol = 2, nrow = 2) 
dev.off()



################################################################################
# Plot median duration by age and sex groups


epi_sub2 = epi_sub[PAT_GENDER_CD!="U",]
# Removed 5 records with unspecified sex
table(epi_sub2$age_cat, epi_sub2$PAT_GENDER_CD)

epi_sub2$sex = ifelse(epi_sub2$PAT_GENDER_CD=="F","Female","Male")

epi_sub2$sex_age = paste(epi_sub2$sex, paste(epi_sub2$age_cat,"years old", sep=' '), sep=",")

# Median duration by ethnicity and sex/age groups
median_group = aggregate(x=epi_sub2$episode.duration,
                                by=list(epi_sub2$sex_age, epi_sub2$start_year,epi_sub2$Ethnicity_POC),
                                FUN=function(x) c(Median=median(x)))
colnames(median_group) = c("Sex_Age","Year","Ethnicity","Median")


# Overall median duration by sex/age groups
median_all = aggregate(x=epi_sub2$episode.duration,
                            by=list(epi_sub2$sex_age,epi_sub2$start_year),
                            FUN=function(x) c(Median=median(x)))
colnames(median_all) = c("Sex_Age","Year", "Median")
median_all$Ethnicity="Aggregated"


# Combine all the calculation results
median_combine = rbind(median_all,median_group)
median_combine$Ethnicity = factor(median_combine$Ethnicity,
                                     levels = c("Aggregated", "White", "POC"))

table(median_combine$Ethnicity)
table(epi_sub2[Ethnicity_POC=="POC",]$start_year, epi_sub2[Ethnicity_POC=="POC",]$sex_age)



### MAKE FIGURE 

Plot_Median_Sex_Age = 
  ggplot(data = median_combine, aes(x= Year, y = Median, group = Ethnicity, color = Ethnicity))+
  scale_y_continuous(name="Median episode duration (days)", limits=c(28, 64), breaks=seq(28,64,5))+
  scale_x_continuous(breaks=seq(2006,2020,2), limits=c(2006, 2021))+
  geom_smooth(aes(y = Median, group = Ethnicity, color = Ethnicity), se=FALSE,formula = y~x,
              method = "loess", size=2)+
  geom_point(data=median_combine[median_combine$Ethnicity=="Aggregated"|
                                   median_combine$Ethnicity=="POC"|
                                   median_combine$Ethnicity=="White",],size=1.5) +
  scale_colour_manual(name = "", values = c("#999999", "#F46D43",  "#313695"),labels = c("Aggregated", "White", "Racial and ethnic minorities")) +
  facet_wrap(~Sex_Age, ncol=3) +
  theme(plot.margin = margin(1,4,1,1, "cm"),
        legend.position="bottom",
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        panel.background = element_blank(), 
        axis.title = element_text(size=20, face="bold"),
        axis.title.x = element_text(vjust=-2),
        axis.title.y = element_text(vjust=4),
        axis.text = element_text(size=20),
        axis.line = element_line(colour = "black"),
        legend.text = element_text(size=20),
        legend.title = element_text(size=20),
        plot.title = element_text(size = 22, face="bold"),
        legend.key.width = unit(2,"cm"),
        legend.key=element_blank(),
        strip.text.x = element_text(size = 20))+
  coord_cartesian(xlim=c(2006,2021),ylim=c(28,64),clip="off")



################################################################################
# Plot % of 180+ days by age and sex groups

# % >180 days by ethnicity
above180_group = aggregate(x=epi_sub2$flag180,
                         by=list(epi_sub2$sex_age, epi_sub2$start_year,epi_sub2$Ethnicity_POC),
                         FUN=function(x) c(Percent=sum(x)/length(x)*100))
colnames(above180_group) = c("Sex_Age","Year","Ethnicity","Percent")

# Overall %
percent_all = aggregate(x=epi_sub2$flag180,
                       by=list(epi_sub2$sex_age,epi_sub2$start_year),
                       FUN=function(x) c(Percent=sum(x)/length(x)*100))
colnames(percent_all) = c("Sex_Age","Year", "Percent")
percent_all$Ethnicity="Aggregated"


# Combine all the calculation results
percent_combine = rbind(percent_all,above180_group)
percent_combine$Ethnicity = factor(percent_combine$Ethnicity,
                                  levels = c("Aggregated", "White", "POC"))

### MAKE FIGURE 

Plot_Percent_Sex_Age = 
  ggplot(data = percent_combine, aes(x= Year, y = Percent, group = Ethnicity, color = Ethnicity))+
  scale_y_continuous(name="% episodes with at least 180 days", limits=c(16, 30), breaks=seq(16,30,2))+
  scale_x_continuous(breaks=seq(2006,2021,2), limits=c(2006, 2021))+
  geom_smooth(aes(y = Percent, group = Ethnicity, color = Ethnicity), se=FALSE,formula = y~x,
              method = "loess", size=2)+
  geom_point(data=percent_combine[percent_combine$Ethnicity=="Aggregated"|
                                    percent_combine$Ethnicity=="POC"|
                                    percent_combine$Ethnicity=="WHITE",],size=1.5) +
  scale_colour_manual(name = "", values = c("#999999", "#F46D43",  "#313695"),labels = c("Aggregated", "White", "Racial and ethnic minorities")) +
  facet_wrap(~Sex_Age, ncol=3) +
  theme(plot.margin = margin(1,4,1,1, "cm"),
        legend.position="bottom",
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        panel.background = element_blank(), 
        axis.title = element_text(size=20, face="bold"),
        axis.title.x = element_text(vjust=-2),
        axis.title.y = element_text(vjust=4),
        axis.text = element_text(size=20),
        axis.line = element_line(colour = "black"),
        legend.text = element_text(size=20),
        legend.title = element_text(size=20),
        plot.title = element_text(size = 22, face="bold"),
        legend.key.width = unit(2,"cm"),
        legend.key=element_blank(),
        strip.text.x = element_text(size = 20))+
  coord_cartesian(xlim=c(2006,2021),ylim=c(16,30),clip="off")

# Save the figure
png(file="C:\\Users\\hd820\\OneDrive - Mass General Brigham\\Data Repository\\IQVIA_analysis\\[P1] MOUD\\Buprenorphine episode\\Result\\Duration by demographics\\Median and Percent_Sex_Age_July26.png",
    width = 55, height = 50, units = 'cm', res = 300)
ggarrange(Plot_Median_Sex_Age,Plot_Percent_Sex_Age, ncol=1,nrow=2,common.legend = TRUE, legend="bottom")
dev.off()

