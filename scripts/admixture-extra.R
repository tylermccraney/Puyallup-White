library(tidyverse)
library(patchwork)
library(readxl)

name_repair <-
  function(names){
    names <- 
      tolower(names) |>
      gsub(pattern="[^A-Za-z0-9_%]+", replacement="_") |> 
      gsub(pattern="%", replacement="percent", fixed=TRUE)
    is_dup <- 
      names %in% names[duplicated(names)]
    if(any(is_dup)){
      suffixes <- 
        ave(names, names, FUN=function(x) paste0("_", seq_along(x)))
      names[is_dup] <- 
        paste0(names[is_dup], suffixes[is_dup])}
    return(names)}

ava <- 
  read_excel(
    path="../data-from-Ava/White River NOR Chinook DNA Data 2009 to 2026_11.13.26.xlsx", 
    sheet="Data", 
    na="", 
    .name_repair=name_repair,
    col_types=c(rep("guess", 2), "date", rep("guess", 12))) |> 
  mutate(date=as.Date(date))

rdat <- 
  readRDS("../data/rdat.RDS")

rdat <- 
  right_join(x=rdat, y=ava)

rdat <- 
  mutate(rdat, day=yday(date), assignment=factor(assignment, levels=c("Spring", "Unknown", "Fall")))

day_breaks <- 
  tibble(
    day=c(yday("2024-06-01"), yday("2024-06-15"), yday("2024-07-01"), yday("2024-07-15"), yday("2024-08-01"), yday("2024-08-15"), yday("2024-09-01")),
    label=c("Jun-01", "Jun-15", "Jul-01", "Jul-15", "Aug-01", "Aug-15", "Sep-01"))

c(153, 246)

indiv_assn_2009_2026 <- 
  ggplot(rdat |> filter(!is.na(day)) |> mutate(done=if_else(year %in% 2021:2026, true=0.5, false=1, missing=NA)), aes(x=day, fill=assignment)) + 
  geom_bar(width=1) + 
  labs(x="FPF Sampling Date", y="Count", tag="A") + 
  scale_x_continuous(breaks=day_breaks$day, labels=day_breaks$label, limits=c(152, 247)) +
  scale_fill_manual(name="GB\nIndividual\nAssignment", values=hcl.colors(3))

indiv_assn_2009_2026

saveRDS(indiv_assn_2009_2026, "../HR27/indiv_assn_2009_2026.rds")

saveRDS(rdat, "../HR27/arrival-times-extra.rds")

ggplot(rdat |> filter(!is.na(day)), aes(x=day, fill=assignment)) + 
  geom_histogram(show.legend=FALSE) + 
  labs(title="White River NORs 2009-2026\nGenetic Stock Assignments", x=NULL) + 
  scale_x_continuous(breaks=day_breaks$day, labels=day_breaks$label, limits=c(152, 247)) +
  scale_fill_manual(name=NULL, values=hcl.colors(3)) + 
  facet_wrap(vars(assignment), ncol=1, scales="free_y")

gdatw <- 
  readRDS("../admixture/gdatw2.RDS")

# remove bad SNP
gdatw <- 
  select(gdatw, -ots_u07_07_161_a1, -ots_u07_07_161_a2)

write_delim(
  mutate(gdatw, ID=paste0("i", ID)), 
  col_names=FALSE, 
  file="../admixture/gdatw3.ped", 
  na="0")

data.frame(Chromosome=1, SNP=paste0("rs", 10001:10251), GD=0, POS=seq(1, 251000000, 1000000)) |> 
  write_delim(col_names=FALSE, file="../admixture/gdatw3.map")

# conda activate admixture_Env
# 
# cd /Users/tylermccraney/Google\ Drive/My\ Drive/Puyallup-White/admixture
# 
# plink --file gdatw3 --make-bed --out gdatw3
# 
# for K in 1 2 3 4; do seed=$RANDOM; admixture -s $seed -j9 --cv=10 gdatw3.bed $K | tee gdatw3_log${K}.out; done
# 
# grep -h CV gdatw3_log* > gdatw3_log.txt

gdatw_cv <- 
  read_delim("../admixture/gdatw3_log.txt", col_names=FALSE) %>% 
  mutate(K=1:nrow(.)) |> 
  select(K, CV_error=X4)

plot(gdatw_cv); lines(gdatw_cv)


tbl2 <- read.table("../admixture/gdatw3.2.Q")

tbl3 <- read.table("../admixture/gdatw3.3.Q")

gdatw_pop <- 
  gsub(pattern="River", replacement="R", gdatw$pop) |> 
  gsub(pattern="Creek", replacement="C") |> 
  gsub(pattern="Hatchery", replacement="H") |> 
  gsub(pattern="Chinook_", replacement="") |> 
  gsub(pattern="Buckley_Trap_", replacement="") |> 
  gsub(pattern="at_", replacement="_") |> 
  gsub(pattern="unclipped", replacement="Fall") |>
  gsub(pattern="_PBT", replacement="Fall") |>
  gsub(pattern="WDFW_FH", replacement="Fall") |>
  gsub(pattern="Spring_Fall_06KK", replacement="Spring_06KK_Baseline") |>
  gsub(pattern="R_24ND", replacement="R_Spring_24ND_Baseline") |>
  gsub(pattern="R_25NI", replacement="R_Spring_25NI_Baseline") |>
  gsub(pattern="fall", replacement="Fall") |>
  gsub(pattern="08HZ", replacement="08HZ_Baseline") |>
  gsub(pattern="98HB", replacement="98HB_Baseline") |>
  gsub(pattern="10JX", replacement="10JX_Baseline") |>
  gsub(pattern="12IP", replacement="12IP_Baseline") |>
  gsub(pattern="__", replacement="_") |>
  gsub(pattern="Hupp_Springs_23LQ", replacement="Hupp_S_Spring_23LQ_Baseline") |>
  gsub(pattern="Minter_C_23LR", replacement="Minter_C_Fall_23LR_Baseline")

rownames(tbl2) <- 
  gdatw$ID

rownames(tbl3) <- 
  gdatw$ID

tbl2$pop <- 
  gdatw_pop

tbl3$pop <- 
  gdatw_pop

tbl2 <- 
  bind_rows(tbl2, tibble(V1=rep(NA, 4), V2=rep(NA, 4), pop=rep(NA, 4)))

tbl3 <- 
  bind_rows(tbl3, tibble(V1=rep(NA, 4), V2=rep(NA, 4), V3=rep(NA, 4), pop=rep(NA, 4)))

rownames(tbl2)[1317:1320] <- 
  paste0("spacer", 1:4)

rownames(tbl3)[1317:1320] <- 
  paste0("spacer", 1:4)

tbl2 <- 
  tbl2[rownames(tbl2)[c(1:225, 1317, 226:966, 1318, 967:1002, 1319, 1003:1060, 1320, 1061:1316)], ]

tbl3 <- 
  tbl3[rownames(tbl3)[c(1:225, 1317, 226:966, 1318, 967:1002, 1319, 1003:1060, 1320, 1061:1316)], ]

# pdf("../admixture/gdatw3_k2_3.pdf", width=13, height=6)
par(mar=c(7, 4, 4, 2) + 0.1, mfrow=c(2, 1))
barplot(t(as.matrix(tbl2[2:1])), col=hcl.colors(2), ylab="Ancestry", border=NA, names.arg=tbl2$pop, las=2, cex.names=0.3, space=0, main=expression(italic(K)==2*`*`), font.main=1)
abline(v=c(226, 968, 1005, 1064), col="white")
mtext(text="Baseline Spring", adj=0.08)
mtext(text="'Spring'")
mtext(text="?", adj=0.73)
mtext(text="'Fall'", adj=0.77)
mtext(text="Baseline Fall", adj=0.90)
barplot(t(as.matrix(tbl3[c(3, 1, 2)])), col=hcl.colors(3), ylab="Ancestry", border=NA, xaxt="n", las=2, cex.names=0.3, space=0, main=expression(italic(K)==3), font.main=1)
abline(v=c(226, 968, 1005, 1064), col="white")
mtext(text="Baseline Spring", adj=0.08)
mtext(text="'Spring'")
mtext(text="?", adj=0.73)
mtext(text="'Fall'", adj=0.77)
mtext(text="Baseline Fall", adj=0.90)
# dev.off()

tbl2s <- 
  arrange(tbl2, V1) |>
  mutate(
    ASSIGNMENT=ifelse(grepl("_Spring_", pop), yes="Spring", no=NA), 
    ASSIGNMENT=ifelse(grepl("_Unknown_", pop), yes="Unknown", no=ASSIGNMENT), 
    ASSIGNMENT=ifelse(grepl("_Fall_", pop), yes="Fall", no=ASSIGNMENT), 
    BASELINE=ifelse(grepl("_Baseline", pop), yes=TRUE, no=FALSE),
    Q=cut(V1, breaks=c(0, 0.4, 0.6, 1), labels=c("Spring", "Hybrid", "Fall"), ordered=TRUE))

tbl2s$ASSIGNMENT <- 
  factor(
    tbl2s$ASSIGNMENT, 
    levels=c("Spring", "Unknown", "Fall"), 
    ordered=TRUE)

as_tibble(tbl2s)

# pdf("../admixture/gdatw2_k2_sorted.pdf", width=13, height=3)
par(mar=c(7, 4, 4, 2) + 0.1)
barplot(t(as.matrix(tbl2s[2:1])), col=hcl.colors(2), ylab="Ancestry", border=NA, names.arg=tbl2s$pop, las=2, cex.names=0.3, space=0, main=expression(italic(K)==2*`*`), font.main=1)
# abline(h=0.5, v=1026, col="white", lty=3)
abline(h=c(0.4, 0.6), v=c(952.5, 1062.5), , col="white")
mtext(text="'Spring'", adj=0.37)
mtext(text="'Hybrid'", adj=0.76)
mtext(text="'Fall'", adj=0.87)
# dev.off()

### Ancestry classification of baseline samples (WRS + GRF)


tibl2s <- 
  rownames_to_column(tbl2s, var="ID") |>
  as_tibble() |>
  filter(!is.na(pop)) |>
  mutate(collection=factor(pop), year=factor(pop))

tibl2s$collection <- 
  factor(
    tibl2s$collection, 
    levels=c(
      "Green_R_Fall_98HB_Baseline", 
      "Voights_C_H_Fall_08HZ_Baseline", 
      "Soos_C_H_Fall_10JX_Baseline", 
      "Green_R_Soos_C_H_Fall_12IP_Baseline", 
      "Minter_C_Fall_23LR_Baseline", 
      "White_R_Spring_06KK_Baseline", 
      "Hupp_S_Spring_23LQ_Baseline", 
      "White_R_Spring_24ND_Baseline", 
      "White_R_Spring_25NI_Baseline", 
      "White_R_Spring_21LC", "White_R_Unknown_21LC", "White_R_Fall_21LC", 
      "White_R_Spring_22LL", "White_R_Unknown_22LL", "White_R_Fall_22LL", 
      "White_R_Spring_23LI", "White_R_Unknown_23LI", "White_R_Fall_23LI", 
      "White_R_Spring_24ND", "White_R_Unknown_24ND", "White_R_Fall_24ND", 
      "White_R_Spring_25NI", "White_R_Unknown_25NI", "White_R_Fall_25NI", 
      "White_R_Spring_26ON", "White_R_Unknown_26ON", "White_R_Fall_26ON"), 
    ordered=TRUE)
  
tibl2s$year <- 
  factor(
    tibl2s$collection, 
    levels=c(
      "Green_R_Fall_98HB_Baseline", 
      "Voights_C_H_Fall_08HZ_Baseline", 
      "Soos_C_H_Fall_10JX_Baseline", 
      "Green_R_Soos_C_H_Fall_12IP_Baseline", 
      "Minter_C_Fall_23LR_Baseline", 
      "White_R_Spring_06KK_Baseline", 
      "Hupp_S_Spring_23LQ_Baseline", 
      "White_R_Spring_24ND_Baseline", 
      "White_R_Spring_25NI_Baseline", 
      "White_R_Spring_21LC", "White_R_Unknown_21LC", "White_R_Fall_21LC", 
      "White_R_Spring_22LL", "White_R_Unknown_22LL", "White_R_Fall_22LL", 
      "White_R_Spring_23LI", "White_R_Unknown_23LI", "White_R_Fall_23LI", 
      "White_R_Spring_24ND", "White_R_Unknown_24ND", "White_R_Fall_24ND", 
      "White_R_Spring_25NI", "White_R_Unknown_25NI", "White_R_Fall_25NI", 
      "White_R_Spring_26ON", "White_R_Unknown_26ON", "White_R_Fall_26ON"), 
    labels=c(
      1998, 
      2008,
      2010,
      2012,
      2023,
      2006,
      2023,
      2024,
      2025,
      2021, 2021, 2021,
      2022, 2022, 2022,
      2023, 2023, 2023,
      2024, 2024, 2024,
      2025, 2025, 2025,
      2026, 2026, 2026)) |> 
  as.character() |> 
  as.numeric()

table(filter(tibl2s, BASELINE==TRUE)$ASSIGNMENT, filter(tibl2s, BASELINE==TRUE)$Q, useNA="ifany")[-2, ]

gg4 <- 
  ggplot(tibl2s |> filter(BASELINE==TRUE), aes(fill=ASSIGNMENT, x=Q)) + 
  geom_bar(position="fill") + 
  labs(title="Baseline Samples (WRS + GRF)", x="Ancestry Classification", y="Proportion") +
  # scale_x_continuous(breaks=day_breaks$day, labels=day_breaks$label) +
  scale_fill_manual(name="GSI\nReporting\nGroup", values=hcl.colors(3)[-2])

gg4

table(filter(tibl2s, BASELINE==TRUE)$collection |> fct_drop(), filter(tibl2s, BASELINE==TRUE)$Q, useNA="ifany")

ggplot(tibl2s |> filter(BASELINE==TRUE), aes(x=Q, y=fct_rev(collection), color=Q)) + 
  geom_count() + 
  labs(title="Baseline Samples (WRS + GRF)", x="Ancestry Classification", y=NULL) +
  # scale_x_continuous(breaks=day_breaks$day, labels=day_breaks$label) +
  scale_color_manual(values=hcl.colors(3)) + 
  theme(legend.position="none")

table(filter(tibl2s, BASELINE==FALSE)$ASSIGNMENT, filter(tibl2s, BASELINE==FALSE)$Q, useNA="ifany")


# White River NOR assignment counts (GSI) are in rows and the ancestry classification counts (ADMIXTURE) are in columns.  We see n=712 'Spring'-assigned fish are also classified as 'Spring' by their ancestry, whereas n=29 of the 'Spring'-assigned fish are classified as 'Hybrid' by their ancestry.  
# 
# Many of the n=36 'Unknown' fish (i.e., fish with posterior probability of GSI assignment to 'Spring' or 'Fall' reporting groups <0.8) are classified as either 'Spring' (n=15) or 'Fall' (n=2) by ancestry.  
# 
# Results for the n=58 'Fall'-assigned fish are interesting. Most of the 'Fall'-assigned fish are classified as either 'Hybrid' (n=33) or 'Spring' (n=10) by their ancestry. This result is consistent with my observation of these individuals in the ${K} = 2^*$ barplot (i.e., they appear admixed).      


gg5 <- 
  ggplot(tibl2s |> filter(BASELINE==FALSE), aes(fill=ASSIGNMENT, x=Q)) + 
  geom_bar(position="fill") + 
  labs(title="WRS NORs 2009-2026", x="Ancestry Classification", y="Proportion") +
  # scale_x_continuous(breaks=day_breaks$day, labels=day_breaks$label) +
  scale_fill_manual(name="GSI\nAssignment", values=hcl.colors(3))

gg5

table(filter(tibl2s, BASELINE==FALSE)$collection |> fct_drop(), filter(tibl2s, BASELINE==FALSE)$Q, useNA="ifany")

indiv_assn_2021_2026 <- 
  ggplot(rdat |> filter(!is.na(day), year %in% 2021:2026), aes(x=day, fill=assignment)) + 
  geom_bar(width=1) + 
  labs(tag="B", x="FPF Sampling Date", y="Count") +
  scale_x_continuous(breaks=day_breaks$day, labels=day_breaks$label, limits=c(152, 247)) +
  scale_fill_manual(name="GB\nIndividual\nAssignment", values=hcl.colors(3))


tibl2sr <- 
  left_join(x=tibl2s, y=rdat, by=join_by(ID==wdfw_id, year)) |> 
  filter(!is.na(day), year %in% 2021:2026)

admix_clas_2021_2026 <- 
  ggplot(tibl2sr, aes(x=day, fill=Q)) + 
  geom_bar(width=1) + 
  labs(tag="C", x="FPF Sampling Date", y="Count") +
  scale_x_continuous(breaks=day_breaks$day, labels=day_breaks$label, limits=c(152, 247)) +
  scale_fill_manual(name="GB\nAncestry\nClassification", values=hcl.colors(3))

ggplot(tibl2sr, aes(x=day, fill=assignment)) + 
  geom_histogram(show.legend=FALSE) + 
  labs(title="White River NORs 2009-2026\nGenetic Stock Assignments", x=NULL) + 
  scale_x_continuous(breaks=day_breaks$day, labels=day_breaks$label) +
  scale_fill_manual(name=NULL, values=hcl.colors(3)) + 
  facet_wrap(vars(Q), ncol=1, scales="free_y")

tibl2sr <- mutate(tibl2sr, week=week(date))



ggplot(tibl2sr, aes(x=week, fill=assignment)) + 
  geom_histogram(show.legend=FALSE) + 
  labs(title="White River NORs 2009-2026\nGenetic Stock Assignments", x=NULL) + 
  # scale_x_continuous(breaks=day_breaks$day, labels=day_breaks$label) +
  scale_fill_manual(name=NULL, values=hcl.colors(3)) + 
  facet_wrap(vars(Q), ncol=1, scales="fixed")

gg2 / gg3

saveRDS(indiv_assn_2009_2026, file="../HR27/indiv_assn_2009_2026.rds")

saveRDS(indiv_assn_2021_2026, file="../HR27/indiv_assn_2021_2026.rds")

saveRDS(admix_clas_2021_2026, file="../HR27/admix_clas_2021_2026.rds")

admix_clas_2021_2026@data

saveRDS(gdatw, file="../admixture/gdatw3.RDS")

saveRDS(tbl2s, file="../admixture/3-tbl2s.RDS")

saveRDS(tbl2, file="../admixture/3-tbl2.RDS")

saveRDS(tbl3, file="../admixture/3-tbl3.RDS")

saveRDS(tibl2s, file="../admixture/3-tibl2s.RDS")

saveRDS(tibl2sr, file="../admixture/3-tibl2sr.RDS")

NOR <- 
  mutate(gdatw, population=gdatw_pop) |>
  filter(grepl(pattern="White_R", population)) |>
  filter(!grepl(pattern="Baseline", population))

write_delim(mutate(NOR[-509], ID=paste0("i", ID)), col_names=FALSE, file="../admixture/NOR3.ped", na="0")

data.frame(Chromosome=1, SNP=paste0("rs", 10001:10251), GD=0, POS=seq(1, 251000000, 1000000)) |>
  write_delim(col_names=FALSE, file="../admixture/NOR3.map")

# plink --file NOR3 --make-bed --out NOR3
# 
# for K in 1 2 3 4; do seed=$RANDOM; admixture -s $seed -j9 --cv=10 NOR3.bed $K | tee NOR3_log${K}.out; done
# 
# grep -h CV NOR3_log* > NOR3_log.txt

NOR_cv <- 
  read_delim("../admixture/NOR3_log.txt", col_names=FALSE) %>% 
  mutate(K=1:nrow(.)) |> 
  select(K, CV_error=X4)

par(mar=c(5, 4, 4, 2) + 0.1, mfrow=c(1, 1))

plot(NOR_cv); lines(NOR_cv)

NOR_1 <- read.table("../admixture/NOR3.1.Q")

NOR_2 <- read.table("../admixture/NOR3.2.Q")

NOR_1$id <- 
  NOR$ID

NOR_2$id <- 
  NOR$ID

NOR_1$pop <- 
  NOR$population

NOR_2$pop <- 
  NOR$population

NOR_2 <- 
  bind_rows(NOR_2, tibble(V1=rep(NA, 2), V2=rep(NA, 2)))

rownames(NOR_2)[836:837] <-
  paste0("spacer", 1:2)

NOR_2 <-
  NOR_2[rownames(NOR_2)[c(1:741, 836, 742:777, 837, 778:835)], ]

# pdf("../admixture/NOR3_k2_3.pdf", width=12, height=6)
par(mar=c(7, 4, 4, 2) + 0.1, mfrow=c(2, 1))
barplot(t(as.matrix(data.frame(V1=c(rep(1, 741), NA, rep(1, length(742:777)), NA, rep(1, length(778:835)))))), col=hcl.colors(3)[1], ylab="Ancestry", border=NA, names.arg=NOR_2$pop, las=2, cex.names=0.3, space=0, main=expression(italic(K)==1*`*`), font.main=1)
abline(v=c(742, 779), col="white")
mtext(text="'Spring'", adj=0.47)
mtext(text="?", adj=0.88)
mtext(text="'Fall'", adj=0.94)
barplot(t(as.matrix(NOR_2[2:1])), col=hcl.colors(3)[-2], ylab="Ancestry", border=NA, xaxt="n", las=2, cex.names=0.3, space=0, main=expression(italic(K)==2), font.main=1)
abline(v=c(742, 779), col="white")
mtext(text="'Spring'", adj=0.47)
mtext(text="?", adj=0.88)
mtext(text="'Fall'", adj=0.94)
# dev.off()

tibl2 <- 
  left_join(
    x=rownames_to_column(tbl2, var="ID") |> select(ID), 
    y=tibl2s)

saveRDS(object=tibl2, file="../data/tibl2.rds")





BL <- 
  mutate(gdatw, population=gdatw_pop, reporting_group=if_else(grepl(pattern="Spring", population), true="Spring", false="Fall", missing=NA)) |>
  select(pop=reporting_group, 2:509) |>
  filter(grepl(pattern="Baseline", population))

write_delim(mutate(BL[-509], ID=paste0("i", ID)), col_names=FALSE, file="../admixture/BL3.ped", na="0")

data.frame(Chromosome=1, SNP=paste0("rs", 10001:10251), GD=0, POS=seq(1, 251000000, 1000000)) |>
  write_delim(col_names=FALSE, file="../admixture/BL3.map")

# plink --file BL3 --make-bed --out BL3
# 
# for K in 1 2 3 4; do seed=$RANDOM; admixture -s $seed -j9 --cv=10 BL3.bed $K | tee BL3_log${K}.out; done
# 
# grep -h CV BL3_log* > BL3_log.txt

BL_cv <- 
  read_delim("../admixture/BL3_log.txt", col_names=FALSE) %>% 
  mutate(K=1:nrow(.)) |> 
  select(K, CV_error=X4)

par(mar=c(5, 4, 4, 2) + 0.1, mfrow=c(1, 1))

plot(BL_cv); lines(BL_cv)

BL_2 <- read.table("../admixture/BL3.2.Q")

BL_2$id <- 
  BL$ID

BL_2$pop1 <- 
  gsub("_Baseline", "", BL$population)

BL_2 <- 
  bind_rows(BL_2, tibble(V1=rep(NA, 1), V2=rep(NA, 1)))

rownames(BL_2)[482] <-
  paste0("spacer", 1)

BL_2 <-
  BL_2[rownames(BL_2)[c(1:225, 482, 226:482)], ]

# pdf("../admixture/BL3_k2_3.pdf", width=12, height=6)
par(mar=c(7, 4, 4, 2) + 0.1, mfrow=c(1, 1))
barplot(t(as.matrix(BL_2[2:1])), col=hcl.colors(2), ylab="Ancestry", names.arg=BL_2$pop1, border=NA, las=2, cex.names=0.3, space=0, main=expression(italic(K)==2), font.main=1)
abline(v=225.5, col="white")
# mtext(text="'Spring'", adj=0.47)
# mtext(text="?", adj=0.88)
# mtext(text="'Fall'", adj=0.94)
# dev.off()

tibl2 <- 
  left_join(
    x=rownames_to_column(tbl2, var="ID") |> select(ID), 
    y=tibl2s) |>
  as_tibble()

saveRDS(object=tibl2, file="../data/tibl2.rds")

ht32tab4 <- readRDS(file="../data/ht32tab4.rds")

ht32tab4 <- left_join(x=ht32tab4, y=tibl2)

table(ht32tab4$ASSIGNMENT, ht32tab4$Q)

table(ht32tab4$ASSIGNMENT, ht32tab4$runtime_genotype2)

table(ht32tab4$Q, ht32tab4$runtime_genotype2)


GRRall <- 
  ggplot(ht32tab3 |> filter(!is.na(day)), aes(x=day, fill=hap.group)) + 
  geom_bar(width=1) + 
  labs(tag="D", x="FPF Sampling Date", y="Count") + 
  scale_x_continuous(breaks=day_breaks$day, labels=day_breaks$label, limits=c(152, 247)) +
  scale_fill_manual(name="GRR\nAllele            ", values=hcl.colors(2))

GRRgen <- 
  ggplot(ht32tab4 |> filter(!is.na(day)), aes(x=day, fill=runtime_genotype2)) + 
  geom_bar(width=1) + 
  labs(tag="E", x="FPF Sampling Date", y="Count") + 
  scale_x_continuous(breaks=day_breaks$day, labels=day_breaks$label, limits=c(152, 247)) +
  scale_fill_manual(name="GRR\nGenotype     ", values=hcl.colors(3))

GRRgen2 <- 
  ggplot(ht32tab4 |> filter(!is.na(day)), aes(x=day, fill=runtime_genotype2)) + 
  geom_bar(width=1, colour="black") + 
  labs(x="FPF Sampling Date", y="Count") + 
  scale_y_log10() +
  scale_x_continuous(breaks=day_breaks$day, labels=day_breaks$label) +
  scale_fill_manual(
    # name=expression(italic(GREB1L*'/'*ROCK1)~Region~'('*GRR*')'~Genotype*':'), 
    name="GRR Genotype", 
    breaks=c("EE", "EL", "LL"), 
    labels=c("Homozygous Early, EE", "Heterozygous, EL", "Homozygous Late, LL"), 
    values=hcl.colors(3)) + 
  facet_wrap(vars(runtime_genotype2), ncol=1) +
  theme(
    legend.position="top", 
    strip.background=element_blank(), 
    strip.text=element_blank(), 
    legend.text=element_text(size=10), 
    legend.title=element_text(size=10))
GRRgen2


# facet_grid(vars(runtime_genotype2), vars(year), scales="free_y") + 
  
ggMain <- 
  indiv_assn_2009_2026 / indiv_assn_2021_2026 / admix_clas_2021_2026 / GRRall / GRRgen + plot_layout(axes="collect", axis_titles="collect")

ggsave(plot=ggMain, "../HR27/ggMain.png", width=6.5, height=8, units="in")

ggsave(plot=GRRgen2, "../HR27/ggFacet.png", width=6.5, height=4, units="in")

ggSelection <- 
  direction_selection1 / direction_selection2 + plot_layout(axes="collect", axis_titles="collect", guides="collect")

ggsave(plot=ggSelection, "../HR27/ggSelection.png", width=5, height=6, units="in")


# evalAdmix -plink BL3 -fname BL3.2.P -qname BL3.2.Q -method corrected -P 9 -o BL3.2.txt
# 
# evalAdmix -plink NOR3 -fname NOR3.2.P -qname NOR3.2.Q -method corrected -P 9 -o NOR3.2.txt


source("~/evalAdmix/visFuns.R")

pop <- gsub("_Baseline", "", BL$population) # N length character vector with each individual population assignment

names(pop) <- BL$ID

q <- as.matrix(read.table("~/Library/CloudStorage/GoogleDrive-tmccraney@nwifc.org/My Drive/Puyallup-White/admixture/BL3.2.Q"))

rownames(q) <- BL$ID

r <- as.matrix(read.table("~/Library/CloudStorage/GoogleDrive-tmccraney@nwifc.org/My Drive/Puyallup-White/admixture/BL3.2.txt"))

ord <- orderInds(pop=pop, q=q)

par(mar=c(5, 4, 4, 2) + 0.1)

plotAdmix(q=q, pop=pop, ord=ord, colorpal=hcl.colors(2, rev=TRUE), drawindslines=FALSE)

plotCorRes(cor_mat=r, pop=pop, ord=ord, title="Admixture evaluation as correlation of residuals", max_z=0.5, min_z=-0.5)



# bsdates <-
#   group_by(rdat, year) |> 
#   summarise(
#     n=n(), 
#     Day_mean=mean(day, na.rm=TRUE), 
#     Day_median=median(day, na.rm=TRUE), 
#     Day_min=min(day, na.rm=TRUE), 
#     Day_max=max(day, na.rm=TRUE),
#     Day_lo50=quantile(day, probs=0.25, na.rm=TRUE),
#     Day_hi50=quantile(day, probs=0.75, na.rm=TRUE),
#     Day_lo95=quantile(day, probs=0.025, na.rm=TRUE),
#     Day_hi95=quantile(day, probs=0.975, na.rm=TRUE),
#     )

boot_ci <- function(x, stat = median, R = 2000, probs = c(0.025, 0.975)) {
  x <- x[!is.na(x)]
  if (length(x) < 2) return(c(NA_real_, NA_real_))
  
  boot_stats <- replicate(R, stat(sample(x, size = length(x), replace = TRUE)))
  quantile(boot_stats, probs = probs, names = FALSE)
}

bsdates <- 
  rdat |>
  group_by(year) |> 
  summarise(
    n = sum(!is.na(day)), # counts non-missing observations
    Day_mean = mean(day, na.rm = TRUE),
    Day_mean_boot_lo95 = boot_ci(day, mean)[1],
    Day_mean_boot_hi95 = boot_ci(day, mean)[2],
    Day_median = median(day, na.rm = TRUE),
    Day_med_boot_lo95 = boot_ci(day, median)[1],
    Day_med_boot_hi95 = boot_ci(day, median)[2],
    Day_min = min(day, na.rm = TRUE),
    Day_max = max(day, na.rm = TRUE),
    Day_lo50 = quantile(day, probs = 0.25, na.rm = TRUE),
    Day_hi50 = quantile(day, probs = 0.75, na.rm = TRUE),
    Day_lo95 = quantile(day, probs = 0.025, na.rm = TRUE),
    Day_hi95 = quantile(day, probs = 0.975, na.rm = TRUE),
    .groups = "drop"
  )

bsdates_selection <- 
  filter(rdat, assignment=="Spring") |>
  group_by(year) |> 
  summarise(
    n = sum(!is.na(day)), # counts non-missing observations
    Day_mean = mean(day, na.rm = TRUE),
    Day_mean_boot_lo95 = boot_ci(day, mean)[1],
    Day_mean_boot_hi95 = boot_ci(day, mean)[2],
    Day_median = median(day, na.rm = TRUE),
    Day_med_boot_lo95 = boot_ci(day, median)[1],
    Day_med_boot_hi95 = boot_ci(day, median)[2],
    Day_min = min(day, na.rm = TRUE),
    Day_max = max(day, na.rm = TRUE),
    Day_lo50 = quantile(day, probs = 0.25, na.rm = TRUE),
    Day_hi50 = quantile(day, probs = 0.75, na.rm = TRUE),
    Day_lo95 = quantile(day, probs = 0.025, na.rm = TRUE),
    Day_hi95 = quantile(day, probs = 0.975, na.rm = TRUE),
    .groups = "drop"
  )

bsdates_selection

# |>
#   rowwise() |>
#   mutate(Day=mean(c(minDay, maxDay)))

sum(bsdates[1:12, 'n']) # 597
597*44

844*4


# direction_selection1 <- 
ggplot(bsdates, aes(x=Day_mean, xmin=Day_mean_boot_lo95, xmax=Day_mean_boot_hi95, y=year)) +
  scale_y_reverse() +
  scale_x_continuous(breaks=day_breaks$day, labels=day_breaks$label) +
  geom_smooth(method="lm", orientation="y") + # 5% pointwise Bayesian credible interval around the conditional mean
  # geom_smooth(method="lm", orientation="y", formula=y~splines::bs(x, 3)) + # 5% pointwise Bayesian credible interval around the conditional mean
  # geom_smooth(method="gam", formula=y~s(x, bs="cr"), orientation="y", colour=viridisLite::plasma(1), fill=viridisLite::plasma(1)) + # 5% pointwise Bayesian credible interval around the conditional mean
  geom_pointrange(shape=21, fill="white") +
  scale_colour_viridis_d(option="C", end=0.8, direction=1) +
  labs(y=NULL, x="Arrival Date", tag="A")
direction_selection1

# direction_selection2 <- 
bind_rows(Population=bsdates, Selection=bsdates_selection, .id="Mean") |>
  ggplot(aes(x=Day_mean, xmin=Day_mean_boot_lo95, xmax=Day_mean_boot_hi95, y=year, colour=`Mean`)) +
  scale_y_reverse() +
  scale_x_continuous(breaks=day_breaks$day, labels=day_breaks$label) +
  scale_colour_viridis_d(option="C", end=0.8, direction=1) +
  geom_smooth(method="lm", orientation="y", se=FALSE) + # 5% pointwise Bayesian credible interval around the conditional mean
  # geom_smooth(method="gam", se=FALSE, formula=y~s(x, bs="cr"), orientation="y") + # 5% pointwise Bayesian credible interval around the conditional mean
  geom_pointrange(shape=21, fill="white", position=position_dodge(width=0.75)) +
  labs(y=NULL, x="FPF Sample Date", tag="B")
direction_selection2

m1 <- mgcv::gam(formula=Day_mean~s(year, bs="cr"), data=bsdates_selection)
m2 <- mgcv::gam(formula=Day_mean~s(year, bs="cr"), data=bsdates)

mean(cbind(Selected=predict(m1) |> round(), Population=predict(m2) |> round(), S=round(predict(m1)-predict(m2)))[,3])

lm1 <- lm(formula=Day_mean~year, data=bsdates_selection)
lm2 <- lm(formula=Day_mean~year, data=bsdates)
cbind(Selected=predict(lm2) |> round(), Population=predict(lm1) |> round())

forAd <- 
  bind_rows(`Population`=bsdates, `Selected`=bsdates_selection, .id="Mean trait") |>
  ggplot(aes(y=Day_mean, ymin=Day_mean_boot_lo95, ymax=Day_mean_boot_hi95, x=year, colour=`Mean trait`)) +
  scale_y_continuous(breaks=day_breaks$day, labels=day_breaks$label) +
  scale_colour_viridis_d(option="C", end=0.8, direction=-1) +
  geom_smooth(method="gam", se=FALSE, formula=y~s(x, bs="cr")) + # 5% pointwise Bayesian credible interval around the conditional mean
  geom_pointrange(shape=21, fill="white", position=position_dodge(width=0.75)) +
  labs(x="Year", y="Arrival Date")

forAd2 <- 
  ggplot(bsdates, aes(y=Day_mean, ymin=Day_mean_boot_lo95, ymax=Day_mean_boot_hi95, x=year)) +
  scale_y_continuous(breaks=day_breaks$day, labels=day_breaks$label) +
  scale_colour_viridis_d(option="C", end=0.8, direction=-1) +
  geom_smooth(method="gam", formula=y~s(x, bs="cr")) + # 5% pointwise Bayesian credible interval around the conditional mean
  geom_pointrange(shape=21, fill="white", position=position_dodge(width=0.75)) +
  labs(x="Year", y="Arrival Date")

ggplot(bsdates, aes(y=Day_mean, ymin=Day_mean_boot_lo95, ymax=Day_mean_boot_hi95, x=year)) +
  scale_y_continuous(breaks=day_breaks$day, labels=day_breaks$label) +
  scale_colour_viridis_d(option="C", end=0.8, direction=-1) +
  geom_smooth(method="lm", formula=y~splines::bs(x, 3)) + # 5% pointwise Bayesian credible interval around the conditional mean
  geom_pointrange(shape=21, fill="white", position=position_dodge(width=0.75)) +
  labs(x="Year", y="Arrival Date")



ggsave(plot=forAd, "../HR27/sel-diff.png", width=5, height=3, units="in")

ggsave(plot=forAd2, "../HR27/time-trend.png", width=4, height=3, units="in")

predict(m2, newdata=tibble(year=2009))

# we know there's always fall
# think's they're from Voights Creek

# ~400 fin clips 2026
# fishermen want more opportunity. not just elder ceremonial 
# sacle aged alraedy

# 5-8 years juv morts
# ~10 per year

# , transform="reverse"
ggSelection <- 
  direction_selection1 / direction_selection2 + plot_layout(axes="collect", axis_titles="collect", guides="collect")

ggsave(plot=ggSelection, "../HR27/ggSelection.png", width=5, height=6, units="in")

smolts <- c(8, 59, 24, 15, 26, 13, 35, 35, 12)

mean(smolts) # ~25/yr

sum(smolts) # ~25/yr

round((sum(smolts)*38*1.3275)/227, 2)
round((sum(smolts)*38)/227, 2)
round((sum(smolts)*38*0.3275)/227, 2)

1900*50.44

547/(547 + 273 + 19)

844/20

# phase 1
c(smolt=227, brood=595) |> sum()
1982-822

1160

c(smolt=227, passed=1439, brood=595) |> sum()


1982*50.44
(2825.02+8626)/227

38 # direct rate

1.3275 # indirect


ggK <- 
  (direction_selection1 + labs(y="Year")) / indiv_assn_2009_2026 + plot_layout(axes="collect", axis_titles="collect")

bsdates$n[12:18] |> sum()




400*43

saveRDS(direction_selection1, "../HR27/direction_selection1.rds")

saveRDS(direction_selection2, "../HR27/direction_selection2.rds")

rcdat <- 
  group_by(tibl2sr, year, ancestry=Q) |> 
  count() |> 
  group_by(year) |> 
  mutate(total=sum(n)) |> 
  ungroup() |>
  mutate(ratio=n/total)

filter(rcdat, ancestry=="Hybrid") |> 
  summarise(
    incorrect_prop=mean(prop), 
    incorrect_sd=sd(prop), 
    correct_prop=mean(n)/mean(total))


filter(rcdat, ancestry == "Hybrid") |>
  summarise(
    total_n = sum(total),
    prop = sum(n) / total_n,
    se = sqrt(prop * (1 - prop) / total_n)
  )

(0.0103)
sqrt(0.0975 * (1 - 0.0975) / 831)
