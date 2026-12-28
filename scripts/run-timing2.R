library(tidyverse)
library(ggtree)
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

dat <- 
  readRDS("../data/dat.RDS")

# select(dat, 299:331) |> 
#   as.matrix.data.frame() |> 
#   is.na() |> 
#   colSums() |> 
#   sort()

# ots37124_12281207 removed for 33% missing data
rtd <-
  select(dat, 3, 335, 299:329, 331) |> 
  rowwise() |> 
  mutate(prop=sum(across(2:34, ~!is.na(.)))/32) |> 
  ungroup() |> 
  relocate(prop, .after=id) |> 
  filter(prop>=0.75)

tdat <- 
  left_join(x=rtd, y=rename(rdat, id=wdfw_id)) |> 
  relocate(36:50, .after=id) |>
  relocate(ots37124_12267397, ots37124_12272852, .after=ots28_11062192) |> 
  relocate(ots37124_12277401, .after=ots28_11073102) |> 
  relocate(ots37124_12310649, .after=ots28_11095755) |> 
  filter(is.na(comment)) |>
  select(-genotypingsuccess, -comment) |> 
  mutate(year=ifelse(is.na(year), yes=(str_extract(string=id, pattern="^\\d{2}") |> as.numeric())+2000, no=year))

tdat <- 
  arrange(tdat, id) |>
  mutate(length=if_else(condition=length>100, true=length/10, false=length), psex=sex, gsex=ots_sexy3_1) |> 
  relocate(49:50, .before=sex)

tdat$gsex <- 
  replace_values(
    tdat$gsex,
    "XX" ~ "F", 
    "XY" ~ "M")

tdat <- 
  mutate(
    tdat, 
    sex=if_else(gsex==psex, true=gsex, false=NA, missing=gsex), 
    sex=if_else(is.na(gsex), true=psex, false=sex))

tdat <- 
  slice(tdat, -535)

tdat32 <- 
  select(tdat, 1, 19:50)

gt32 <- 
  separate_wider_position(tdat32, cols=2:33, widths=c(a1=1, a2=1), names_sep="_") |>
  column_to_rownames(var="id") |>
  as.matrix()

ht32 <- 
  haplo.stats::haplo.em(geno=gt32, locus.label=names(select(tdat, 19:50)))

ht32haps <- 
  ht32$haplotype

E0L1 <- 
  mutate(
    ht32haps, 
    ots28_11023212=recode_values(ots28_11023212, "A" ~ 0, "G" ~ 1),
    ots28_11025336=recode_values(ots28_11025336, "A" ~ 0, "C" ~ 1),
    ots28_11033282=recode_values(ots28_11033282, "G" ~ 0, "A" ~ 1),
    ots28_11062192=recode_values(ots28_11062192, "C" ~ 0, "G" ~ 1),
    ots37124_12267397=recode_values(ots37124_12267397, "T" ~ 0, "C" ~ 1),
    ots37124_12272852=recode_values(ots37124_12272852, "T" ~ 0, "C" ~ 1),
    ots28_11070757=recode_values(ots28_11070757, "A" ~ 0, "G" ~ 1),
    ots28_11071377=recode_values(ots28_11071377, "T" ~ 0, "C" ~ 1),
    ots28_11072994=recode_values(ots28_11072994, "C" ~ 0, "T" ~ 1),
    ots28_11073102=recode_values(ots28_11073102, "T" ~ 0, "A" ~ 1),
    ots37124_12277401=recode_values(ots37124_12277401, "T" ~ 0, "A" ~ 1),
    ots28_11073668=recode_values(ots28_11073668, "T" ~ 0, "A" ~ 1),
    ots28_11075348=recode_values(ots28_11075348, "G" ~ 0, "A" ~ 1),
    ots28_11075712=recode_values(ots28_11075712, "C" ~ 0, "T" ~ 1),
    ots28_11077016=recode_values(ots28_11077016, "C" ~ 0, "T" ~ 1),
    ots28_11077172=recode_values(ots28_11077172, "G" ~ 0, "A" ~ 1),
    # ots37124_12281207=recode_values(ots37124_12281207, "T" ~ 0, "A" ~ 1), # low quality SNP
    ots28_11077576=recode_values(ots28_11077576, "A" ~ 0, "G" ~ 1),
    ots28_11095755=recode_values(ots28_11095755, "T" ~ 0, "A" ~ 1),
    ots37124_12310649=recode_values(ots37124_12310649, "A" ~ 0, "T" ~ 1),
    ots28_11143508=recode_values(ots28_11143508, "A" ~ 0, "G" ~ 1),
    ots28_11160599=recode_values(ots28_11160599, "T" ~ 0, "G" ~ 1),
    ots28_11164637=recode_values(ots28_11164637, "A" ~ 0, "C" ~ 1),
    ots28_11186543=recode_values(ots28_11186543, "T" ~ 0, "A" ~ 1),
    ots28_11201129=recode_values(ots28_11201129, "G" ~ 0, "T" ~ 1),
    ots28_11202190=recode_values(ots28_11202190, "C" ~ 0, "T" ~ 1),
    ots28_11202400=recode_values(ots28_11202400, "T" ~ 0, "C" ~ 1),
    ots28_11202863=recode_values(ots28_11202863, "A" ~ 0, "C" ~ 1),
    ots28_11205423=recode_values(ots28_11205423, "G" ~ 0, "A" ~ 1),
    ots28_11205993=recode_values(ots28_11205993, "C" ~ 0, "T" ~ 1), 
    ots28_11206740=recode_values(ots28_11206740, "C" ~ 0, "T" ~ 1),
    ots28_11207428=recode_values(ots28_11207428, "G" ~ 0, "T" ~ 1),
    ots28_11210919=recode_values(ots28_11210919, "C" ~ 0, "T" ~ 1))


E0L1 <- 
  as.matrix(E0L1)

E0L1s <- 
  scale(E0L1)

E0L1sd <- 
  dist(E0L1s)

E0L1sdh <- 
  hclust(E0L1sd, method="ward.D2")


cd <- 
  ggtree(as.dendrogram(E0L1sdh)) %<+%
  tibble(label=as.character(1:27), allele=cutree(E0L1sdh, k=2) |> factor(levels=1:2, labels=c("E", "L"))) +
  geom_tippoint(aes(label=label, color=allele), shape=15, show.legend=FALSE) +
  scale_color_manual(values=hcl.colors(3)[-2]) +
  labs(title='hclust(*, "ward.D2")') + 
  theme_dendrogram()


gg0 <- 
  tibble(Var1=factor(1:27, levels=E0L1sdh$order, ordered=TRUE), hap.prob=ht32$hap.prob, allele=cutree(E0L1sdh, k=2) |> factor(levels=1:2, labels=c("E", "L"))) |>
  ggplot(aes(x=hap.prob, y=Var1, fill=allele)) + 
  geom_col(show.legend=FALSE) +
  geom_hline(yintercept=c(1.5, 11.5, 19.5), linetype="dashed") + 
  annotate(geom="text", x=Inf, y=c(1, 6.5, 15.5, 23.5), label=c("Late", "Recombinant\nLate", "Early", "Recombinant\nEarly"), hjust=1) +
  scale_fill_manual(name=NULL, values=hcl.colors(3)[-2]) +
  scale_x_continuous(labels=scales::label_percent()) +
  labs(x="Frequency", title="White River NORs 2021-2026", y=NULL) +
  theme(panel.grid=element_blank())


rownames(E0L1) <- 
  1:27

df <- 
  as.data.frame(as.table(E0L1)) |> 
  left_join(y=tibble(Var1=factor(1:27), hap.prob=ht32$hap.prob)) |>
  mutate(Freq=factor(Freq, levels=c(0, 1), labels=c("Early", "Late")))

df$Var1 <- 
  factor(df$Var1, levels=E0L1sdh$order, ordered=TRUE)



gg1 <- 
  ggplot(df, aes(x=Var2, y=Var1, fill=Freq)) + 
  geom_tile() +
  geom_vline(xintercept=c(7.5, 20.5), colour="white", linewidth=0.33, linetype="dashed") +
  annotate(geom="text", x=c(4, 14, 26.5), y=19, colour="white", label=c("italic('GREB1L')", "intergenic~region", "italic('ROCK1')"), parse=TRUE) +
  scale_fill_manual(name=NULL, values=hcl.colors(3)[-2]) +
  labs(x="SNP", y=NULL, title=expression(italic('GREB1L')/italic('ROCK1')~Region~(GRR))) +
  theme(axis.text.x=element_text(angle=270, hjust=0, vjust=0.4), panel.grid=element_blank())



cd + gg0 + gg1


#### Comparing the temporal distribution of *GREB1L/ROCK1* Region (GRR) alleles and genotypes with respect to genetic stock assignments
ht32tab <- 
  tibble(
    indx.subj=ht32$indx.subj, 
    subj.id=ht32$subj.id, 
    hap1=ht32$hap1code, 
    hap2=ht32$hap2code, 
    post=ht32$post)

ht32tab1 <- 
  group_by(ht32tab, indx.subj, subj.id) |> 
  slice_max(post) |> 
  ungroup() |> 
  arrange(indx.subj) |>
  mutate(ID=rownames(gt32))

haplogroups <-
  list(
    L=E0L1sdh$order[1:11],
    E=E0L1sdh$order[12:27])

df1 <- 
  tibble(hap=1:27, hap.prob=ht32$hap.prob)

df1 <- 
  mutate(
    df1, 
    hap.group=factor(
      hap, 
      levels=c(haplogroups$E, haplogroups$L), 
      labels=c(rep("E", length(haplogroups$E)), rep("L", length(haplogroups$L)))))

ht32tab1 <- 
  left_join(x=ht32tab1, y=df1, by=join_by(hap1==hap)) |> 
  rename(hap1.prob=hap.prob, hap1.group=hap.group) |> 
  left_join(y=df1, by=join_by(hap2==hap)) |> 
  rename(hap2.prob=hap.prob, hap2.group=hap.group)

ht32tab1 <- 
  left_join(x=ht32tab1, y=select(tdat, 1:17), by=join_by(ID==id))


ht32tab2 <- 
  pivot_longer(ht32tab1, cols=c(hap1, hap2), names_to="allele", names_prefix="hap", names_transform=list(allele=as.integer), values_to="hap") |>
  group_by(hap) |> 
  count(sort=TRUE) |> 
  ungroup() |>
  left_join(y=df1[-2]) |> 
  group_by(hap.group) %>%
  mutate(hap.rank=ntile(hap.group, n=nrow(.)), haplotype=paste0(hap.group, hap.rank))

ht32tab3 <- 
  pivot_longer(ht32tab1, cols=c(hap1, hap2), names_to="allele", names_prefix="hap", names_transform=list(allele=as.integer), values_to="hap") |>
  left_join(y=df1[-2]) |> 
  left_join(y=ht32tab2) |>
  mutate(day=yday(date), year=year(date)) |> 
  mutate(year=ifelse(is.na(year), yes=(str_extract(string=ID, pattern="^\\d{2}") |> as.numeric())+2000, no=year))


ht32tab2$haplotype <- 
  factor(ht32tab2$haplotype, levels=c("E1", "E10", "E11", "E12", "E2", "E3", "E4", "E5", "E6", "E7", "E8", "E9", "L1", "L10", "L2", "L3", "L4", "L5", "L6", "L7", "L8", "L9"), labels=c("E01", "E10", "E11", "E12", "E02", "E03", "E04", "E05", "E06", "E07", "E08", "E09", "L01", "L10", "L02", "L03", "L04", "L05", "L06", "L07", "L08", "L09")) |> 
  as.character()

ht32tab3$haplotype <- 
  factor(ht32tab3$haplotype, levels=c("E1", "E10", "E11", "E12", "E2", "E3", "E4", "E5", "E6", "E7", "E8", "E9", "L1", "L10", "L2", "L3", "L4", "L5", "L6", "L7", "L8", "L9"), labels=c("E01", "E10", "E11", "E12", "E02", "E03", "E04", "E05", "E06", "E07", "E08", "E09", "L01", "L10", "L02", "L03", "L04", "L05", "L06", "L07", "L08", "L09")) |> 
  as.character()

ht32tab4 <- 
  left_join(x=ht32tab1, y=ht32tab2[-2:-4], by=join_by(hap1==hap)) |> 
  rename(haplotype1=haplotype) |> 
  left_join(y=ht32tab2[-2:-4], by=join_by(hap2==hap)) |> 
  rename(haplotype2=haplotype) |>
  mutate(runtime_genotype1=paste(haplotype1, haplotype2, sep="/"), runtime_genotype2=paste0(hap1.group, hap2.group), day=yday(date)) |> 
  mutate(year=ifelse(is.na(year), yes=(str_extract(string=ID, pattern="^\\d{2}") |> as.numeric())+2000, no=year))


ht32tab4$runtime_genotype2 <- 
  factor(ht32tab4$runtime_genotype2, levels=c("EE", "EL", "LE", "LL"), labels=c("EE", "EL", "EL", "LL"))

ht32tab3$assignment <- 
  replace_values(ht32tab3$assignment, NA ~ "Unknown")

ht32tab3$assignment <-
  factor(ht32tab3$assignment, levels=c("Spring", "Unknown", "Fall"))

ht32tab4$assignment <- 
  replace_values(ht32tab4$assignment, NA ~ "Unknown")

ht32tab4$assignment <-
  factor(ht32tab4$assignment, levels=c("Spring", "Unknown", "Fall"))

day_breaks <- 
  tibble(
    day=c(yday("2024-06-01"), yday("2024-06-15"), yday("2024-07-01"), yday("2024-07-15"), yday("2024-08-01")),
    label=c("Jun-01", "Jun-15", "Jul-01", "Jul-15", "Aug-01"))


gg2 <- 
  ggplot(ht32tab3 |> filter(!is.na(day)), aes(x=day, fill=haplotype)) + 
  geom_bar(width=1) + 
  labs(title="White River NORs 2021-2026", x=NULL) + 
  scale_x_continuous(breaks=day_breaks$day, labels=day_breaks$label) +
  scale_fill_discrete(palette=hcl.colors)

GRRall <- 
  ggplot(ht32tab3 |> filter(!is.na(day)), aes(x=day, fill=hap.group)) + 
  geom_bar(width=1) + 
  labs(tag="D", x=NULL) + 
  scale_x_continuous(breaks=day_breaks$day, labels=day_breaks$label, limits=c(152, 247)) +
  scale_fill_manual(name="GRR\nHaplotype", values=hcl.colors(2))

GRRgen <- 
  ggplot(ht32tab4 |> filter(!is.na(day)), aes(x=day, fill=runtime_genotype2)) + 
  geom_bar(width=1) + 
  labs(tag="E", x=NULL) + 
  scale_x_continuous(breaks=day_breaks$day, labels=day_breaks$label, limits=c(152, 247)) +
  scale_fill_manual(name="GRR\nGenotype", values=hcl.colors(3))

gg5 <- 
  ggplot(ht32tab4 |> filter(!is.na(day)), aes(x=day, fill=assignment)) + 
  geom_bar(width=1) + 
  labs(title="White River NORs 2021-2026", x=NULL) + 
  scale_x_continuous(breaks=day_breaks$day, labels=day_breaks$label) +
  scale_fill_manual(values=hcl.colors(3, palette="Viridis"))

# gg2
gg3 / gg4 / gg5

mutate(ht32tab4, week=week(date)) |> 
  group_by(week, set=assignment) |> count() 

mutate(ht32tab4, week=week(date)) |> 
  group_by(week, set=runtime_genotype2) |> 
  count() 

week("2024-06-03")


|> 
  ggplot(aes(x=week, y=n, fill=assignment)) + geom_col()

gg6 <- 
  ggplot(ht32tab3, aes(fill=hap.group, x=assignment)) + 
  geom_bar() + 
  facet_wrap(facet=vars(year), ncol=1) + 
  scale_fill_manual(name="allele", values=hcl.colors(3)[-2])

gg7 <- 
  ggplot(ht32tab3, aes(fill=hap.group, x=assignment)) + 
  geom_bar(position="fill") + 
  facet_wrap(facet=vars(year), ncol=1) + 
  labs(y="proportion") +
  scale_fill_manual(name="allele", values=hcl.colors(3)[-2])

gg8 <- 
  ggplot(ht32tab4, aes(fill=runtime_genotype2, x=assignment)) + 
  geom_bar() + 
  facet_wrap(facet=vars(year), ncol=1) +
  scale_fill_manual(name="genotype", values=hcl.colors(3))

gg9 <- 
  ggplot(ht32tab4, aes(fill=runtime_genotype2, x=assignment)) + 
  geom_bar(position="fill") + 
  facet_wrap(facet=vars(year), ncol=1) +
  labs(y="proportion") +
  scale_fill_manual(name="genotype", values=hcl.colors(3))

gg6 + gg7 + plot_layout(guides='collect')

gg8 + gg9 + plot_layout(guides='collect')


saveRDS(object=ht32tab3, file="../data/ht32tab3.rds")
saveRDS(object=ht32tab4, file="../data/ht32tab4.rds")

#### GRR genotypes in Hardy-Weinberg Equilibrium 2021-2025 (both individually and combined). Not in HWE when 2026 added, or 2026 individually, 2026 spring, and 2026 non-spring.

(gf0 <- pull(ht32tab4, runtime_genotype2) |> table(useNA="ifany") |> c())

HardyWeinberg::HWChisq(gf0)

#
(gf1 <- filter(ht32tab4, year==2021) |> pull(runtime_genotype2) |> table(useNA="ifany") |> c())

HardyWeinberg::HWChisq(gf1)

#
(gf2 <- filter(ht32tab4, year==2022) |> pull(runtime_genotype2) |> table(useNA="ifany") |> c())

HardyWeinberg::HWChisq(gf2)

#
(gf3 <- filter(ht32tab4, year==2023) |> pull(runtime_genotype2) |> table(useNA="ifany") |> c())

HardyWeinberg::HWChisq(gf3)

#
(gf4 <- filter(ht32tab4, year==2024) |> pull(runtime_genotype2) |> table(useNA="ifany") |> c())

HardyWeinberg::HWChisq(gf4)

#
(gf5 <- filter(ht32tab4, year==2025) |> pull(runtime_genotype2) |> table(useNA="ifany") |> c())

HardyWeinberg::HWChisq(gf5)

#
(gf6 <- filter(ht32tab4, year==2026) |> pull(runtime_genotype2) |> table(useNA="ifany") |> c())

HardyWeinberg::HWChisq(gf6)

#
(gf1_5 <- filter(ht32tab4, year %in% 2021:2025) |> pull(runtime_genotype2) |> table(useNA="ifany") |> c())

HardyWeinberg::HWChisq(gf1_5)

#
(gfS <- filter(ht32tab4, assignment=="Spring") |> pull(runtime_genotype2) |> table(useNA="ifany") |> c())

HardyWeinberg::HWChisq(gfS)

#
(gfUF <- filter(ht32tab4, assignment!="Spring") |> pull(runtime_genotype2) |> table(useNA="ifany") |> c())

HardyWeinberg::HWChisq(gfUF)

