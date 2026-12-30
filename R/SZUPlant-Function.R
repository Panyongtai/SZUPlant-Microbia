library(tidyverse)
library(magrittr)
library(ggplot2)
library(microeco)#citation("microeco") ?microeco ?microtable
library(pheatmap)
##########################################################
#########--Green Space Plant type/ Health risk--##########
##########################################################
# 设置工作路径 
# 路径位置####
setwd("D:/paper/PHD/20250114szuplantmicrobia/1.2Table")
getwd()
# 载入数据####
otu <- read.csv("otu.csv", row.names = 1)       # 所有OTU表格
group <- read.csv("group.csv", row.names = 1)   # 样本信息表
tax <- read.csv("tax.csv", row.names = 1)       # 分类注释表
# print group
print(head(otu))
print(head(tax))
print(head(group))
tax%<>%tidy_taxonomy
mt <- microtable$new(
  sample_table = group,  # ???????????????
  otu_table = otu,       # OTU?????????
  tax_table = tax,        # ???????????????
)
mt
#calculate Abundance####
mt$cal_abund()
## return taxa_abund list in the object
class(mt$taxa_abund)
# show part of the relative abundance at Domains level
mt$taxa_abund$Phylum[1:5, 1:5]
#save the taxa abundance file
mt$save_abund(dirpath = "taxa_abund")
#alpha diversity####
mt$cal_alphadiv(PD = FALSE)
# return alpha_diversity in the object
class(mt$alpha_diversity)
# save alpha_diversity to a directory
mt$save_alphadiv(dirpath = "alpha_diversity")
#beta diversity####
mt$cal_betadiv(unifrac = F)
# return beta_diversity list in the object
class(mt$beta_diversity)
# save beta_diversity to a directory
mt$save_betadiv(dirpath = "beta_diversity")
#all abundance##################
#1.all domain phylum abundance####
t1 <- trans_abund$new(dataset = mt, taxrank = "Phylum", ntaxa = 8, groupmean = "Plant")
# Require ggalluvial package
library(ggalluvial)
# Plot with x-axis (Plant) ordered from smallest to largest
t1 <- trans_abund$new(dataset = mt, taxrank = "Phylum", ntaxa = 15, groupmean = "Plant")
g1 <- t1$plot_bar(others_color = "grey70", legend_text_italic = FALSE, coord_flip = F,clustering = F)+ 
  theme_classic() + 
  theme(axis.title.y = element_text(size = 18),
        axis.text.x = element_text(angle = 30, hjust = 1, size = 11))
g1
ggsave("0.0 abundance_Phylum.pdf", g1, width = 16, height = 10)
ggsave("0.0 abundance_Phylum.png", g1, width = 16, height = 10) 
#check data 
str(mt)
colnames(mt$sample_table)
head(mt$sample_table)
unique(mt$sample_table$Plant)
t1 <- trans_abund$new(dataset = mt, taxrank = "Class", ntaxa = 150, groupmean = "Plant")
g1 <- t1$plot_bar(others_color = "grey70", legend_text_italic = FALSE, coord_flip = F,clustering = F)+ 
  theme_classic() + 
  theme(axis.title.y = element_text(size = 18),
        axis.text.x = element_text(angle = 30, hjust = 1, size = 11))
g1
ggsave("0.0 abundance_Class_15.pdf", g1, width = 16, height = 10)
ggsave("0.0 abundance_Class_15.png", g1, width = 16, height = 10) 
t1 <- trans_abund$new(dataset = mt, taxrank = "Class", ntaxa = 15)
# require package ggh4x, first run install.packages("ggh4x") if not installed
g1 <- t1$plot_bar(others_color = "grey70", facet ="Plant", xtext_keep = FALSE, legend_text_italic = FALSE, barwidth = 1)+ 
  theme_classic() + 
  theme(axis.title.y = element_text(size = 18),
        axis.text.x = element_text(angle = 30, hjust = 1, size = 5))
g1
ggsave("0.0 abundance_Class_Plant.pdf", g1, width = 16, height = 10)
ggsave("0.0 abundance_Class_Plant.png", g1, width = 16, height = 10) 
t1 <- trans_abund$new(dataset = mt, taxrank = "Phylum", ntaxa = 15)
# require package ggh4x, first run install.packages("ggh4x") if not installed
g1 <- t1$plot_bar(others_color = "grey70", facet = "Plant", xtext_keep = FALSE, legend_text_italic = FALSE, barwidth = 1)+ 
  theme_classic() + 
  theme(axis.title.y = element_text(size = 18),
        axis.text.x = element_text(angle = 30, hjust = 1, size = 5))
g1
ggsave("0.0f abundance_Phylum_Plant.pdf", g1, width = 16, height = 10)
ggsave("0.0f abundance_Phylum_Plant.png", g1, width = 16, height = 10) 
##########################################################
##########################################################
################-------Result1----------##################
##########################################################
###############--------Plant type--------#################
#2.venn####
tmp <- mt$merge_samples("Plant")
t13 <- trans_venn$new(tmp, ratio = "seqratio")
g9<-t13$plot_venn()
g9
ggsave("2.venn_Plant.pdf", g9, width = 16, height = 10)
ggsave("2.venn_Plant.png", g9, width = 16, height = 10)
#2.a diversity####
t14 <- trans_alpha$new(dataset = mt, group = "Plant")
t14$cal_diff(method = "anova", formula = "Plant")
head(t14$res_diff)
t14$cal_diff(method = "wilcox")
t14$cal_diff(method = "anova")
#p1<-t14$plot_alpha(measure = "Fish", shape = "Plant", add = "jitter", y_start = 0.1, y_increase = 0.1)
#p2<-t14$plot_alpha(measure = "ACE", shape = "Plant", add = "jitter", y_start = 0.1, y_increase = 0.1)
p3<-t14$plot_alpha(measure = "Shannon", shape = "Plant", add = "jitter", y_start = 0.1, y_increase = 0.1)
p4<-t14$plot_alpha(measure = "Simpson", shape = "Plant", add = "jitter", y_start = 0.1, y_increase = 0.1)
combined_plot <- ggarrange(p3, p4, 
                           labels = c("A", "B"), # ????????????
                           ncol = 2, nrow = ) # ??????????????????
combined_plot
ggsave("2.1 a_diversity_Plant.pdf", combined_plot, width = 16, height = 10)
ggsave("2.1 a_diversity_Plant.png", combined_plot, width = 16, height = 10)
#2.PCoA b diversity####
library(microeco)
library(magrittr)
library(ggplot2)
library(aplot)
# Clone dataset and perform PCoA
dataset <- clone(mt)
t1 <- trans_beta$new(dataset = dataset, group = "Plant", measure = "bray")
t1$cal_ordination(method = "PCoA")
# Extract axis scores and perform differential testing
tmp <- t1$res_ordination$scores
t2 <- trans_env$new(dataset = dataset, add_data = tmp[, 1:2])
t2$cal_diff(group = "Plant", method = "anova")
# Plot PCoA and differential results
p1 <- t1$plot_ordination(plot_color = "Plant", plot_shape = "Plant", 
                         plot_type = c("point", "chull")) +
  theme_bw() +  # Use black and white theme
  theme(panel.grid.major = element_blank(),  # Remove major grid lines
        panel.grid.minor = element_blank(),  # Remove minor grid lines
        panel.background = element_blank()) +  # Remove panel background color
  geom_vline(xintercept = 0, linetype = 2) + 
  geom_hline(yintercept = 0, linetype = 2)
p1
#p1 <- t1$plot_ordination(plot_color = "Plant", plot_shape = "Plant", plot_type = c("point", "ellipse"))
p2 <- t2$plot_diff(measure = "PCo1", add_sig = TRUE) + theme_bw() + coord_flip() +
  theme(legend.position = "none", axis.title.x = element_blank(), axis.text.y = element_blank(),
        panel.grid.major = element_blank(),  # Remove major grid lines
        panel.grid.minor = element_blank(),  # Remove minor grid lines
        panel.background = element_blank())
p3 <- t2$plot_diff(measure = "PCo2", add_sig = TRUE) + theme_bw() +
  theme(legend.position = "none", axis.title.y = element_blank(), axis.text.x = element_blank(),
        panel.grid.major = element_blank(),  # Remove major grid lines
        panel.grid.minor = element_blank(),  # Remove minor grid lines
        panel.background = element_blank())
# Combine plots and set limits
g <- p1 %>% insert_top(p2, height = 0.2) %>% insert_right(p3, width = 0.2)
x_lim <- range(tmp[, 1]) * 1.2
y_lim <- range(tmp[, 2]) * 1.2
# Apply limits and finalize the plot
p1 <- p1 + scale_y_continuous(limits = y_lim, expand = c(0, 0)) +
  scale_x_continuous(limits = x_lim, expand = c(0, 0))
p2 <- p2 + scale_y_continuous(limits = x_lim, expand = c(0, 0)) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
p3 <- p3 + scale_y_continuous(limits = y_lim, expand = c(0, 0)) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
# Final display of combined plot
g1 <- p1 %>% insert_top(p2, height = 0.2) %>% insert_right(p3, width = 0.2)
g1
# save g to computer
ggsave("2.2 β_diversity_PCoA_Plant.pdf", g1, width = 5, height= 4)
ggsave("2.2 β_diversity_PCoA_Plant.png", g1, width = 5, height= 4)
t1$cal_anosim(group = "Plant")
t1$res_anosim
t1$cal_anosim(group = "Plant", paired = TRUE)
t1$res_anosim
t1 <- trans_beta$new(dataset = dataset, group = "Plant", measure = "bray")
# calculate and plot sample distances within groups
t1$cal_group_distance(within_group = TRUE)
# return t1$res_group_distance
# perform Wilcoxon Rank Sum and Signed Rank Tests
t1$cal_group_distance_diff(method = "wilcox")
# plot_group_order parameter can be used to adjust orders in x axis
g2<-t1$plot_group_distance(add = "mean")
g2
ggsave("2.3 β_diversity_box_Plant.pdf", g2, width = 5, height= 4)
ggsave("2.3 β_diversity_box_Plant.png", g2, width = 5, height= 4)
tmp <- clone(mt)
tmp$sample_table %<>% subset(Plant%in% c("Tree","Shrub","Grass"))
tmp$tidy_dataset()
t1 <- trans_beta$new(dataset = tmp, group = "Plant")
g10 <- t1$plot_clustering(group = "Plant", replace_name = c("Plant")) 
g10
ggsave("2.4 distence_Plant.pdf", g10, width = 16, height= 10)
ggsave("2.4 distence_Plant.png", g10, width = 16, height= 10)
#2.Abundance####
#Fig.4a Bacteria Phylum level####
# 使用 trans_abund 计算丰度，按Phylum层级、分组求平均
t1 <- trans_abund$new(dataset = mt, taxrank = "Phylum", ntaxa = 10, groupmean = "Plant")
g7 <- t1$plot_bar(others_color = "grey70", legend_text_italic = FALSE)
g7 + theme_classic() + theme(axis.title.y = element_text(size = 18))
ggsave("2.0 Phylum10_barplot_Plant.png", g7, width = 3, height = 4)
ggsave("2.0 Phylum10_barplot_Plant.pdf", g7, width = 3, height = 4)
#Fig.4a donut and radar charts####
t1 <- trans_abund$new(dataset = mt, taxrank = "Phylum", ntaxa = 10, groupmean = "Plant")
t1$plot_donut(label = FALSE)
g7 <-t1$plot_donut(label = TRUE)
g7
ggsave("2.0 Phylum10_donutplot_Plant.png", g7, width = 5, height = 4)
ggsave("2.0 Phylum10_donutplot_Plant.pdf", g7, width = 5, height = 4)
#Fig.5a Bacteria Class level####
#Fig.5a donut and radar charts####
t1 <- trans_abund$new(dataset = mt, taxrank = "Class", ntaxa = 10, groupmean = "Plant")
t1$plot_donut(label = FALSE)
g7 <-t1$plot_donut(label = TRUE)
g7
ggsave("2.0 Class10_donutplot_Plant.png", g7, width = 5, height = 4)
ggsave("2.0 Class10_donutplot_Plant.pdf", g7, width = 5, height = 4)
###############-----------diff----------##################
#2. diff####
#LDA
t15 <- trans_diff$new(dataset = mt, method = "lefse", group = "Plant", alpha = 0.05, lefse_subgroup = NULL)
# see t1$res_diff for the result
# From v0.8.0, threshold is used for the LDA score selection.
t15$plot_diff_bar(threshold = 1)
# we show 20 taxa with the highest LDA (log10)
g10<-t15$plot_diff_bar(use_number = 1:30, width = 0.8, group_order = c("Tree","Shrub","Grass"))
g10
ggsave("2.5 Bacteria_LDA.pdf", g10, width = 16, height= 10)
ggsave("2.5 Bacteria_LDA.png", g10, width = 16, height= 10)
# show part of the table
t15$res_diff[1:5, c(1, 3, 4, 6)]
t15$plot_diff_abund(use_number = 1:30)
t15$plot_diff_abund(fill = "Plant", alpha = 0.05, add_sig = FALSE)
t15$plot_diff_abund(group_order = c("Tree","Shrub","Grass"))
t15$plot_diff_abund(coord_flip = FALSE)
t15$plot_diff_abund(plot_type = "errorbar")
t15$plot_diff_abund(plot_type = "barerrorbar", coord_flip = FALSE)
t15$plot_diff_abund(plot_type = "ggviolin", coord_flip = FALSE)
g12=t15$plot_diff_abund(plot_type = "barerrorbar", errorbar_addpoint = FALSE, errorbar_color_black = TRUE, plot_SE = TRUE)
g12
# Now we can see that more taxa names appear in the tree
ggsave("2.6 Bacteria_diff.pdf", g12, width = 16, height= 10)
ggsave("2.6 Bacteria_diff.png", g12, width = 16, height= 10)

#Fig.4b anova Phylum####
unique(merged_df$Plant)
library(microeco)
library(dplyr)
library(ggplot2)
library(cowplot)
library(reshape2)

# ==========================================
# 1. 差异分析与数据导出
# ==========================================
t16 <- trans_diff$new(dataset = mt, method = "anova", group = "Plant", 
                      taxa_level = "Phylum", filter_thres = 0.0000001)

# 统一设置分组顺序
groups_vec <- c("Tree", "Shrub", "Grass")
t16$group_order <- groups_vec

# 导出原始结果
write.csv(t16$res_diff, "anova_result_Phylum.csv", row.names = FALSE)
write.csv(t16$res_abund, "abundance_table_Phylum.csv", row.names = TRUE)

# ==========================================
# 2. 数据合并与格式转化
# ==========================================
abundance_data <- t16$res_abund
anova_data <- t16$res_diff

# 合并丰度与显著性结果
# 注意：microeco 结果中丰度表的组名通常是 'Plant'，差异表是 'Group'
merged_df <- merge(abundance_data, anova_data, 
                   by.x = c("Taxa", "Plant"), 
                   by.y = c("Taxa", "Group"), 
                   all.x = TRUE)

# 核心优化：确保 Plant 列是因子且顺序正确
merged_df$Plant <- factor(merged_df$Plant, levels = groups_vec)

# 筛选具有显著性差异的分类单元 (Letter 不同)
sig_taxa_list <- merged_df %>%
  group_by(Taxa) %>%
  summarise(n_letters = n_distinct(Letter, na.rm = TRUE), .groups = 'drop') %>%
  filter(n_letters > 1) %>%
  pull(Taxa)

# 准备绘图数据
plot_df <- merged_df %>%
  filter(Taxa %in% sig_taxa_list) %>%
  mutate(Taxa_clean = gsub(".*p__", "", Taxa)) # 优化：正则表达式提取门名

# 计算组间最大差异和显著性星级
diff_df <- plot_df %>%
  group_by(Taxa, Taxa_clean) %>%
  summarise(
    max_mean = max(Mean),
    min_mean = min(Mean),
    diff = max_mean - min_mean,
    se_pooled = sqrt(mean(SE^2, na.rm = TRUE)),
    ci_low = diff - 1.96 * se_pooled,
    ci_high = diff + 1.96 * se_pooled,
    n_letters = n_distinct(Letter),
    .groups = 'drop'
  ) %>%
  mutate(stars = case_when(n_letters >= 3 ~ "***", n_letters == 2 ~ "**", TRUE ~ "*"))

# 排序
taxa_order <- diff_df$Taxa_clean[order(diff_df$diff, decreasing = TRUE)]
plot_df$Taxa_clean <- factor(plot_df$Taxa_clean, levels = taxa_order)
diff_df$Taxa_clean <- factor(diff_df$Taxa_clean, levels = taxa_order)
# ==========================================
# 3. 优化可视化：添加 abc 显著性标记
# ==========================================

# 计算每个柱子顶端的位置（Mean + SE）用于放置字母
plot_df <- plot_df %>%
  mutate(y_pos = Mean * 100 + (SE * 100))

# P1: 左侧比例图 - 增加字母标注
p1 <- ggplot(plot_df, aes(x = Taxa_clean, y = Mean * 100, fill = Plant)) +
  # 使用 position_dodge 确保柱子和字母是对齐的
  geom_col(position = position_dodge(width = 0.8), width = 0.7, color = "white", size = 0.1) +
  geom_errorbar(aes(ymin = (Mean - SE) * 100, ymax = (Mean + SE) * 100), 
                position = position_dodge(width = 0.8), width = 0.3) +
  # 核心添加：显著性字母
  geom_text(aes(y = y_pos, label = Letter), 
            position = position_dodge(width = 0.8), 
            vjust = -0.5, size = 3.5, color = "black") +
  scale_fill_manual(
    values = c("Tree" = "#D73027", "Shrub" = "#FDB863", "Grass" = "#4575B4")
  ) +
  coord_flip() + # 翻转坐标轴，使物种名在 Y 轴
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) + # 给字母留出顶部空间
  labs(y = "Proportions (%)", x = "Phylum", fill = "Plant Type") +
  theme_minimal() +
  theme(
    axis.text.y = element_text(size = 10, face = "italic", color = "black"),
    panel.grid.major.y = element_blank(),
    legend.position = "top"
  )

# P2 的修改：建议将星级改为具体的 P 值描述或保留，与 P1 呼应
p2 <- ggplot(diff_df, aes(x = diff * 100, y = Taxa_clean)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  geom_errorbarh(aes(xmin = ci_low * 100, xmax = ci_high * 100), height = 0.3, color = "black") +
  geom_point(aes(color = "Diff"), size = 2.5) +
  scale_color_manual(values = c("Diff" = "#D73027")) +
  labs(x = "Max Difference (%)", y = "") +
  theme_minimal() +
  theme(
    axis.text.y = element_blank(),
    panel.grid.major.y = element_blank(),
    legend.position = "none"
  )

# 组合图
final_plot <- plot_grid(p1, p2, align = 'h', rel_widths = c(1.8, 1))
final_plot
# 保存
ggsave("Fig4b_Phylum_ANOVA_with_Letters.pdf", final_plot, width = 12, height = 7)

#Fig.5b anova Class####
unique(merged_df$Plant)
library(microeco)
library(dplyr)
library(ggplot2)
library(cowplot)
library(reshape2)

# ==========================================
# 1. 差异分析与数据导出
# ==========================================
t16 <- trans_diff$new(dataset = mt, method = "anova", group = "Plant", 
                      taxa_level = "Class", filter_thres = 0.0000001)

# 统一设置分组顺序
groups_vec <- c("Tree", "Shrub", "Grass")
t16$group_order <- groups_vec

# 导出原始结果
write.csv(t16$res_diff, "anova_result_Class.csv", row.names = FALSE)
write.csv(t16$res_abund, "abundance_table_Class.csv", row.names = TRUE)

# ==========================================
# 2. 数据合并与格式转化
# ==========================================
abundance_data <- t16$res_abund
anova_data <- t16$res_diff

# 合并丰度与显著性结果
# 注意：microeco 结果中丰度表的组名通常是 'Plant'，差异表是 'Group'
merged_df <- merge(abundance_data, anova_data, 
                   by.x = c("Taxa", "Plant"), 
                   by.y = c("Taxa", "Group"), 
                   all.x = TRUE)

# 核心优化：确保 Plant 列是因子且顺序正确
merged_df$Plant <- factor(merged_df$Plant, levels = groups_vec)

# 筛选具有显著性差异的分类单元 (Letter 不同)
sig_taxa_list <- merged_df %>%
  group_by(Taxa) %>%
  summarise(n_letters = n_distinct(Letter, na.rm = TRUE), .groups = 'drop') %>%
  filter(n_letters > 1) %>%
  pull(Taxa)

# 准备绘图数据
plot_df <- merged_df %>%
  filter(Taxa %in% sig_taxa_list) %>%
  mutate(Taxa_clean = gsub(".*p__", "", Taxa)) # 优化：正则表达式提取门名

# 计算组间最大差异和显著性星级
diff_df <- plot_df %>%
  group_by(Taxa, Taxa_clean) %>%
  summarise(
    max_mean = max(Mean),
    min_mean = min(Mean),
    diff = max_mean - min_mean,
    se_pooled = sqrt(mean(SE^2, na.rm = TRUE)),
    ci_low = diff - 1.96 * se_pooled,
    ci_high = diff + 1.96 * se_pooled,
    n_letters = n_distinct(Letter),
    .groups = 'drop'
  ) %>%
  mutate(stars = case_when(n_letters >= 3 ~ "***", n_letters == 2 ~ "**", TRUE ~ "*"))

# 排序
taxa_order <- diff_df$Taxa_clean[order(diff_df$diff, decreasing = TRUE)]
plot_df$Taxa_clean <- factor(plot_df$Taxa_clean, levels = taxa_order)
diff_df$Taxa_clean <- factor(diff_df$Taxa_clean, levels = taxa_order)
# ==========================================
# 3. 优化可视化：添加 abc 显著性标记
# ==========================================

# 计算每个柱子顶端的位置（Mean + SE）用于放置字母
plot_df <- plot_df %>%
  mutate(y_pos = Mean * 100 + (SE * 100))

# P1: 左侧比例图 - 增加字母标注
p1 <- ggplot(plot_df, aes(x = Taxa_clean, y = Mean * 100, fill = Plant)) +
  # 使用 position_dodge 确保柱子和字母是对齐的
  geom_col(position = position_dodge(width = 0.8), width = 0.7, color = "white", size = 0.1) +
  geom_errorbar(aes(ymin = (Mean - SE) * 100, ymax = (Mean + SE) * 100), 
                position = position_dodge(width = 0.8), width = 0.3) +
  # 核心添加：显著性字母
  geom_text(aes(y = y_pos, label = Letter), 
            position = position_dodge(width = 0.8), 
            vjust = -0.5, size = 3.5, color = "black") +
  scale_fill_manual(
    values = c("Tree" = "#D73027", "Shrub" = "#FDB863", "Grass" = "#4575B4")
  ) +
  coord_flip() + # 翻转坐标轴，使物种名在 Y 轴
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) + # 给字母留出顶部空间
  labs(y = "Proportions (%)", x = "Class", fill = "Plant Type") +
  theme_minimal() +
  theme(
    axis.text.y = element_text(size = 10, face = "italic", color = "black"),
    panel.grid.major.y = element_blank(),
    legend.position = "top"
  )

# P2 的修改：建议将星级改为具体的 P 值描述或保留，与 P1 呼应
p2 <- ggplot(diff_df, aes(x = diff * 100, y = Taxa_clean)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  geom_errorbarh(aes(xmin = ci_low * 100, xmax = ci_high * 100), height = 0.3, color = "black") +
  geom_point(aes(color = "Diff"), size = 2.5) +
  scale_color_manual(values = c("Diff" = "#D73027")) +
  labs(x = "Max Difference (%)", y = "") +
  theme_minimal() +
  theme(
    axis.text.y = element_blank(),
    panel.grid.major.y = element_blank(),
    legend.position = "none"
  )

# 组合图
final_plot <- plot_grid(p1, p2, align = 'h', rel_widths = c(1.8, 1))
final_plot
# 保存
ggsave("Fig4b_Class_ANOVA_with_Letters.pdf", final_plot, width = 12, height = 7)


#Fig.5b anova Species####
unique(merged_df$Plant)
library(microeco)
library(dplyr)
library(ggplot2)
library(cowplot)
library(reshape2)

# ==========================================
# 1. 差异分析与数据导出
# ==========================================
t16 <- trans_diff$new(dataset = mt, method = "anova", group = "Plant", 
                      taxa_level = "Species", filter_thres = 0.0000001)

# 统一设置分组顺序
groups_vec <- c("Tree", "Shrub", "Grass")
t16$group_order <- groups_vec

# 导出原始结果
write.csv(t16$res_diff, "anova_result_Species.csv", row.names = FALSE)
write.csv(t16$res_abund, "abundance_table_Species.csv", row.names = TRUE)

# ==========================================
# 2. 数据合并与格式转化
# ==========================================
abundance_data <- t16$res_abund
anova_data <- t16$res_diff

# 合并丰度与显著性结果
# 注意：microeco 结果中丰度表的组名通常是 'Plant'，差异表是 'Group'
merged_df <- merge(abundance_data, anova_data, 
                   by.x = c("Taxa", "Plant"), 
                   by.y = c("Taxa", "Group"), 
                   all.x = TRUE)

# 核心优化：确保 Plant 列是因子且顺序正确
merged_df$Plant <- factor(merged_df$Plant, levels = groups_vec)

# 筛选具有显著性差异的分类单元 (Letter 不同)
sig_taxa_list <- merged_df %>%
  group_by(Taxa) %>%
  summarise(n_letters = n_distinct(Letter, na.rm = TRUE), .groups = 'drop') %>%
  filter(n_letters > 1) %>%
  pull(Taxa)

# 准备绘图数据
plot_df <- merged_df %>%
  filter(Taxa %in% sig_taxa_list) %>%
  mutate(Taxa_clean = gsub(".*p__", "", Taxa)) # 优化：正则表达式提取门名

# 计算组间最大差异和显著性星级
diff_df <- plot_df %>%
  group_by(Taxa, Taxa_clean) %>%
  summarise(
    max_mean = max(Mean),
    min_mean = min(Mean),
    diff = max_mean - min_mean,
    se_pooled = sqrt(mean(SE^2, na.rm = TRUE)),
    ci_low = diff - 1.96 * se_pooled,
    ci_high = diff + 1.96 * se_pooled,
    n_letters = n_distinct(Letter),
    .groups = 'drop'
  ) %>%
  mutate(stars = case_when(n_letters >= 3 ~ "***", n_letters == 2 ~ "**", TRUE ~ "*"))

# 排序
taxa_order <- diff_df$Taxa_clean[order(diff_df$diff, decreasing = TRUE)]
plot_df$Taxa_clean <- factor(plot_df$Taxa_clean, levels = taxa_order)
diff_df$Taxa_clean <- factor(diff_df$Taxa_clean, levels = taxa_order)
# ==========================================
# 3. 优化可视化：添加 abc 显著性标记
# ==========================================

# 计算每个柱子顶端的位置（Mean + SE）用于放置字母
plot_df <- plot_df %>%
  mutate(y_pos = Mean * 100 + (SE * 100))

# P1: 左侧比例图 - 增加字母标注
p1 <- ggplot(plot_df, aes(x = Taxa_clean, y = Mean * 100, fill = Plant)) +
  # 使用 position_dodge 确保柱子和字母是对齐的
  geom_col(position = position_dodge(width = 0.8), width = 0.7, color = "white", size = 0.1) +
  geom_errorbar(aes(ymin = (Mean - SE) * 100, ymax = (Mean + SE) * 100), 
                position = position_dodge(width = 0.8), width = 0.3) +
  # 核心添加：显著性字母
  geom_text(aes(y = y_pos, label = Letter), 
            position = position_dodge(width = 0.8), 
            vjust = -0.5, size = 3.5, color = "black") +
  scale_fill_manual(
    values = c("Tree" = "#D73027", "Shrub" = "#FDB863", "Grass" = "#4575B4")
  ) +
  coord_flip() + # 翻转坐标轴，使物种名在 Y 轴
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) + # 给字母留出顶部空间
  labs(y = "Proportions (%)", x = "Species", fill = "Plant Type") +
  theme_minimal() +
  theme(
    axis.text.y = element_text(size = 10, face = "italic", color = "black"),
    panel.grid.major.y = element_blank(),
    legend.position = "top"
  )

# P2 的修改：建议将星级改为具体的 P 值描述或保留，与 P1 呼应
p2 <- ggplot(diff_df, aes(x = diff * 100, y = Taxa_clean)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  geom_errorbarh(aes(xmin = ci_low * 100, xmax = ci_high * 100), height = 0.3, color = "black") +
  geom_point(aes(color = "Diff"), size = 2.5) +
  scale_color_manual(values = c("Diff" = "#D73027")) +
  labs(x = "Max Difference (%)", y = "") +
  theme_minimal() +
  theme(
    axis.text.y = element_blank(),
    panel.grid.major.y = element_blank(),
    legend.position = "none"
  )

# 组合图
final_plot <- plot_grid(p1, p2, align = 'h', rel_widths = c(1.8, 1))
final_plot
# 保存
ggsave("Fig4b_Species_ANOVA_with_Letters.pdf", final_plot, width = 12, height = 7)


#ANCOM-BC2 一组进行比较，选出显著差异####
#ancombc2 只能进行两两比较 group 里面有 Tree Shrub Grass 三种类型
#eg:Genus level Tree vs Grass####
#Tree Grass
#标签名称重复，取消
library(microeco)
library(ggplot2)
library(ggrepel)
#显示全部显著标签用上下箭头标注上调和下调#####
# 克隆原始对象
mt_sub <- mt$clone()
# 只保留 Tree 和 Grass 的样本
mt_sub$sample_table <- mt_sub$sample_table[mt_sub$sample_table$Plant %in% c("Tree", "Grass"), ]
mt_sub$otu_table <- mt_sub$otu_table[, rownames(mt_sub$sample_table)]
# 跑 ANCOM-BC2
t_tree_grass <- trans_diff$new(
  dataset = mt_sub,
  method = "ancombc2",
  group = "Plant",
  taxa_level = "Genus",
  filter_thres = 0.0000001
)
# 查看结果表
head(t_tree_grass$res_diff)
colnames(t_tree_grass$res_diff)
# 提取显著 OTU
sig_phylum <- subset(t_tree_grass$res_diff, Factors != "(Intercept)" & P.adj < 0.05)
lfc_table <- sig_phylum[, c("Taxa", "Factors", "lfc", "P.adj")]
lfc_table <- lfc_table[order(lfc_table$lfc, decreasing = TRUE), ]
# 优化后的火山图函数
plot_volcano_label <- function(trans_diff_obj, padj_thresh = 0.05, lfc_thresh = 0.5) {
  # 提取结果
  res <- trans_diff_obj$res_diff
  res <- subset(res, Factors != "(Intercept)")
  res$negLogP <- -log10(res$P.adj + 1e-10) # 避免 log(0)
  # 分类显著性
  res$Significance <- "Not significant"
  res$Significance[res$P.adj < padj_thresh & res$lfc > lfc_thresh] <- "Upregulated (Tree > Grass)"
  res$Significance[res$P.adj < padj_thresh & res$lfc < -lfc_thresh] <- "Downregulated (Tree < Grass)"
  # 统计数量
  up_count <- sum(res$Significance == "Upregulated (Tree > Grass)")
  down_count <- sum(res$Significance == "Downregulated (Tree < Grass)")
  total_count <- nrow(res)
  # 仅对显著分类加标签，基于 Taxa 去重
  res$label <- ""
  sig_res <- res[res$Significance != "Not significant", ]
  sig_res <- sig_res[!duplicated(sig_res$Taxa), ] # 去重，确保每个 Taxa 只显示一次
  res$label[match(sig_res$Taxa, res$Taxa)] <- sig_res$Taxa
  # 创建火山图，确保所有点（包括非显著）显示
  p <- ggplot(res, aes(x=lfc, y=negLogP, color=Significance)) +
    geom_point(size=2, alpha=0.7) +
    geom_text_repel(aes(label=label), size=3, max.overlaps = 10) +
    scale_color_manual(values=c("Downregulated (Tree < Grass)"="#1E90FF", # Dodger Blue
                                "Upregulated (Tree > Grass)"="#FF4500", # Orange Red
                                "Not significant"="grey")) +
    theme_bw() +
    labs(x="Log Fold Change", y="-log10(FDR)", color="Significance",
         title=paste("Volcano Plot - Up:", up_count, "Down:", down_count, "Total:", total_count)) +
    geom_vline(xintercept=c(-lfc_thresh, lfc_thresh), linetype="dashed", color="black") +
    geom_hline(yintercept=-log10(padj_thresh), linetype="dashed", color="black") +
    theme(legend.position = "right")
  return(p)
}
# 使用示例，调整阈值
plot_volcano_label(t_tree_grass, padj_thresh = 0.05, lfc_thresh = 0.3)
#显示各自上调和下调前5个显著的用上下箭头标注上调和下调#####
#把火山图上上下调箭头直接放在标签旁边
library(microeco)
library(ggplot2)
library(ggrepel)

# Clone the original object
mt_sub <- mt$clone()
# Keep only Tree and Grass samples
mt_sub$sample_table <- mt_sub$sample_table[mt_sub$sample_table$Plant %in% c("Tree", "Grass"), ]
mt_sub$otu_table <- mt_sub$otu_table[, rownames(mt_sub$sample_table)]

# Run ANCOM-BC2
t_tree_grass <- trans_diff$new(
  dataset = mt_sub,
  method = "ancombc2",
  group = "Plant",
  taxa_level = "Genus",
  filter_thres = 0.0000001
)

# Volcano plot function
plot_volcano_label <- function(trans_diff_obj, padj_thresh = 0.05, lfc_thresh = 0.05, 
                               top_n = 15, show_all_sig = FALSE, simplify_label = TRUE, 
                               point_size = 2, alpha = 0.6, font_size = 3,
                               output_prefix = "volcano_plot") {
  # Check data
  if (is.null(trans_diff_obj$res_diff)) {
    stop("trans_diff_obj must contain a res_diff data frame.")
  }
  
  res <- trans_diff_obj$res_diff
  res <- subset(res, !is.na(P.adj) & !is.na(lfc) & Factors != "(Intercept)")
  res$negLogP <- -log10(res$P.adj + 1e-10)
  
  if (nrow(res) == 0) {
    warning("No valid data points after filtering.")
    return(ggplot() + geom_text(aes(x = 0, y = 0, label = "No data")) + theme_void())
  }
  
  # Significance classification
  res$Significance <- "Not significant"
  res$Significance[res$P.adj < padj_thresh & res$lfc > lfc_thresh] <- "Upregulated (Tree > Grass)"
  res$Significance[res$P.adj < padj_thresh & res$lfc < -lfc_thresh] <- "Downregulated (Tree < Grass)"
  
  up_count <- sum(res$Significance == "Upregulated (Tree > Grass)", na.rm = TRUE)
  down_count <- sum(res$Significance == "Downregulated (Tree < Grass)", na.rm = TRUE)
  total_count <- nrow(res)
  
  # Label handling
  res$label <- ""
  sig_res <- res[res$Significance != "Not significant", ]
  if (nrow(sig_res) > 0) {
    if (show_all_sig) {
      res$label[res$Significance != "Not significant"] <- res$Taxa[res$Significance != "Not significant"]
    } else {
      sig_res <- sig_res[order(abs(sig_res$lfc), decreasing = TRUE), ]
      sig_res <- sig_res[!duplicated(sig_res$Taxa), ]
      top_taxa <- head(sig_res, min(top_n, nrow(sig_res)))
      res$label[match(top_taxa$Taxa, res$Taxa)] <- top_taxa$Taxa
    }
  }
  
  # Simplify labels to Genus level
  if (simplify_label && any(res$label != "")) {
    res$label <- gsub(".*__", "", res$label)
  }
  
  # Set shapes
  res$shape <- ifelse(res$Significance == "Upregulated (Tree > Grass)", 24,
                      ifelse(res$Significance == "Downregulated (Tree < Grass)", 25, 21))
  
  # Volcano plot
  p <- ggplot(res, aes(x = lfc, y = negLogP)) +
    geom_point(aes(shape = Significance, fill = Significance), size = point_size, alpha = alpha, color = "black") +
    scale_shape_manual(values = c(
      "Downregulated (Tree < Grass)" = 25,  # ▼
      "Not significant" = 21,               # ●
      "Upregulated (Tree > Grass)" = 24     # ▲
    ), guide = "legend") +
    scale_fill_manual(values = c(
      "Downregulated (Tree < Grass)" = "#1E90FF",
      "Upregulated (Tree > Grass)" = "#FF4500",
      "Not significant" = "grey"
    )) +
    geom_text_repel(data = subset(res, label != ""),
                    aes(label = label),
                    color = "black",
                    size = font_size, max.overlaps = 20, box.padding = 0.5, show.legend = FALSE) +
    theme_bw() +
    labs(
      x = "Log2 Fold Change",
      y = "-log10(FDR)",
      fill = "Significance",
      shape = "Significance",
      title = paste("Volcano Plot - Up:", up_count, "Down:", down_count, "Total:", total_count)
    ) +
    geom_vline(xintercept = c(-lfc_thresh, lfc_thresh), linetype = "dashed", color = "black") +
    geom_hline(yintercept = -log10(padj_thresh), linetype = "dashed", color = "black") +
    theme(legend.position = "right",
          plot.title = element_text(hjust = 0.5),
          legend.key.size = unit(0.8, "lines"))
  
  # Save figure
  ggsave(paste0(output_prefix, ".png"), plot = p, width = 10, height = 8, dpi = 300)
  ggsave(paste0(output_prefix, ".pdf"), plot = p, width = 10, height = 8)
  
  return(p)
}

# Example usage
plot_volcano_label(t_tree_grass, padj_thresh = 0.05, lfc_thresh = 0.3, top_n = 15, simplify_label = TRUE, output_prefix = "Tree_vs_Grass")

#颜色：红色上调（Plant：Tree > Grass）、蓝色下调（Plant：Tree < Grass）、灰色不显著
#阈值：
#padj_thresh：FDR 校正显著性阈值
#lfc_thresh：log fold change 阈值，过滤微小变化
#虚线：表示显著性和 fold change 阈值
# 使用示例（请根据你的实际数据对象名称调整）
# p <- plot_volcano_topN_dual(t_tree_grass, 
#                             padj_thresh = 0.2, 
#                             lfc_thresh = 0.3, 
#                             topN = 5,
#                             point_size = 2.5,
#                             label_size = 3)
# print(p)
# 如果要保存图片
# ggsave("volcano_plot.pdf", p, width = 12, height = 8, dpi = 300)
#Fig.6a&b&c Bacteria ancombc2批量进行两两比较全部注释####
# 1. Load necessary libraries
library(microeco)
library(ggplot2)
library(ggrepel)

# 2. Prepare the dataset for analysis
# Clone the original dataset object (assuming 'mt' is your microtable object)
#Bacteria <- clone(mt)
# Filter the taxa table to include only Bacteria
#Bacteria$tax_table <- subset(Bacteria$tax_table, Domain == "d__Bacteria")
# Tidy the dataset after filtering
#Bacteria$tidy_dataset()
mt_sub <- mt$clone()

# Define the three pairwise comparisons
comparisons <- list(
  c("Tree", "Shrub"),
  c("Tree", "Grass"),
  c("Shrub", "Grass")
)

# Initialize a list to store the ANCOM-BC2 results
t_results <- list()

# 3. Perform pairwise differential abundance analysis using a loop
for (comp in comparisons) {
  # Create a temporary subset for the current comparison
  mt_temp <- mt_sub$clone()
  mt_temp$sample_table <- mt_temp$sample_table[mt_temp$sample_table$Plant %in% comp, ]
  mt_temp$otu_table <- mt_temp$otu_table[, rownames(mt_temp$sample_table)]
  
  # Run ANCOM-BC2 on the subsetted data
  t_result <- trans_diff$new(
    dataset = mt_temp,
    method = "ancombc2",
    group = "Plant",
    taxa_level = "Species",
    filter_thres = 0.0000001
  )
  
  # Store the results with a clear name (e.g., "Tree_vs_Shrub")
  t_results[[paste(comp[1], comp[2], sep = "_vs_")]] <- t_result
}

# 4. Define a custom function to generate and save volcano plots
plot_volcano_label <- function(trans_diff_obj, base, other, 
                               padj_thresh = 0.05, lfc_thresh = 0.3,
                               top_n = 15, show_all_sig = FALSE, simplify_label = TRUE,
                               point_size = 2, alpha = 0.6, font_size = 3,
                               output_prefix = "volcano") {
  
  # Check if the results exist and subset the data
  if (is.null(trans_diff_obj$res_diff)) {
    stop("trans_diff_obj must contain a res_diff data frame.")
  }
  res <- trans_diff_obj$res_diff
  res <- subset(res, !is.na(P.adj) & !is.na(lfc) & Factors != "(Intercept)")
  if (nrow(res) == 0) {
    warning("No valid data points after filtering.")
    return(ggplot() + geom_text(aes(x = 0, y = 0, label = "No data")) + theme_void())
  }
  
  # Calculate -log10(P.adj) for plotting
  res$negLogP <- -log10(res$P.adj + 1e-10)
  
  # Define labels for upregulated, downregulated, and non-significant taxa
  up_label <- paste("Upregulated (", base, ">", other, ")", sep = "")
  down_label <- paste("Downregulated (", base, "<", other, ")", sep = "")
  ns_label <- "Not significant"
  
  # Assign significance categories to each taxon
  res$Significance <- ns_label
  res$Significance[res$P.adj < padj_thresh & res$lfc > lfc_thresh] <- up_label
  res$Significance[res$P.adj < padj_thresh & res$lfc < -lfc_thresh] <- down_label
  
  # Count the number of significant taxa
  up_count <- sum(res$Significance == up_label, na.rm = TRUE)
  down_count <- sum(res$Significance == down_label, na.rm = TRUE)
  total_count <- nrow(res)
  
  # Prepare labels for the top significant taxa
  res$label <- ""
  sig_res <- res[res$Significance != ns_label, ]
  if (nrow(sig_res) > 0) {
    if (show_all_sig) {
      res$label[res$Significance != ns_label] <- res$Taxa[res$Significance != ns_label]
    } else {
      sig_res <- sig_res[order(abs(sig_res$lfc), decreasing = TRUE), ]
      sig_res <- sig_res[!duplicated(sig_res$Taxa), ]
      top_taxa <- head(sig_res, min(top_n, nrow(sig_res)))
      res$label[match(top_taxa$Taxa, res$Taxa)] <- top_taxa$Taxa
    }
  }
  
  # --- START OF MODIFICATION ---
  # The original code had a section here to simplify the labels
  # to only show the Genus name. This has been removed to fulfill
  # the user's request for full taxonomic labels.
  # The `res$label` column now retains the full classification.
  # --- END OF MODIFICATION ---
  
  # Define colors and shapes for the plot
  shape_values <- c(24, 21, 25) # Up-tri, solid circle, down-tri
  fill_values <- c("#FF4500", "grey", "#1E90FF")
  color_values <- c("#FF4500", "grey20", "#1E90FF")
  names(shape_values) <- names(fill_values) <- names(color_values) <- c(up_label, ns_label, down_label)
  
  # Create the ggplot object
  p <- ggplot(res, aes(x = lfc, y = negLogP)) +
    geom_point(aes(shape = Significance, fill = Significance),
               size = point_size, alpha = alpha, color = "black") +
    scale_shape_manual(values = shape_values, guide = "legend") +
    scale_fill_manual(values = fill_values, name = "Significance") +
    scale_color_manual(values = color_values, name = "Significance") +
    geom_text_repel(data = subset(res, label != ""),
                    aes(label = label, color = Significance),
                    size = font_size, max.overlaps = 20, box.padding = 0.5, show.legend = FALSE) +
    theme_bw() +
    labs(
      x = "Log2 Fold Change",
      y = "-log10(FDR)",
      shape = "Significance",
      title = paste("Volcano Plot - Up:", up_count, "Down:", down_count, "Total:", total_count)
    ) +
    geom_vline(xintercept = c(-lfc_thresh, lfc_thresh), linetype = "dashed", color = "black") +
    geom_hline(yintercept = -log10(padj_thresh), linetype = "dashed", color = "black") +
    theme(legend.position = "right",
          plot.title = element_text(hjust = 0.5),
          legend.key.size = unit(0.8, "lines"))
  
  # Save the plot in PNG and PDF formats
  filename <- paste0("Bacteria_", output_prefix, "_", base, "_vs_", other)
  ggsave(paste0(filename, ".png"), plot = p, width = 5, height = 4, dpi = 300)
  ggsave(paste0(filename, ".pdf"), plot = p, width = 5, height = 4)
  return(p)
}

# 5. Generate and save the volcano plots for all three comparisons
for (comp in names(t_results)) {
  comparison <- strsplit(comp, "_vs_")[[1]]
  base <- comparison[1]
  other <- comparison[2]
  plot_volcano_label(t_results[[comp]], base, other, 
                     padj_thresh = 0.05, lfc_thresh = 0.3, 
                     output_prefix = "volcano")
}

#Fig.6a&b&c Bacteria ancombc2批量进行两两比较全部注释（美化版）####
# 1. Load necessary libraries
library(microeco)
library(ggplot2)
library(ggrepel)

# 2. Prepare the dataset for analysis
mt_sub <- mt$clone()

# Define the three pairwise comparisons
comparisons <- list(
  c("Tree", "Shrub"),
  c("Tree", "Grass"),
  c("Shrub", "Grass")
)

# Initialize a list to store the ANCOM-BC2 results
t_results <- list()

# 3. Perform pairwise differential abundance analysis using a loop
for (comp in comparisons) {
  mt_temp <- mt_sub$clone()
  mt_temp$sample_table <- mt_temp$sample_table[mt_temp$sample_table$Plant %in% comp, ]
  mt_temp$otu_table <- mt_temp$otu_table[, rownames(mt_temp$sample_table)]
  
  t_result <- trans_diff$new(
    dataset = mt_temp,
    method = "ancombc2",
    group = "Plant",
    taxa_level = "Species",
    filter_thres = 0.0000001
  )
  
  t_results[[paste(comp[1], comp[2], sep = "_vs_")]] <- t_result
}

# 4. Enhanced custom function to generate beautiful volcano plots
plot_volcano_label <- function(trans_diff_obj, base, other, 
                               padj_thresh = 0.05, lfc_thresh = 0.3,
                               top_n = 15, show_all_sig = FALSE,
                               point_size = 2.5, alpha = 0.7, font_size = 3.5,
                               output_prefix = "volcano") {
  
  if (is.null(trans_diff_obj$res_diff)) {
    stop("trans_diff_obj must contain a res_diff data frame.")
  }
  
  res <- trans_diff_obj$res_diff
  res <- subset(res, !is.na(P.adj) & !is.na(lfc) & Factors != "(Intercept)")
  if (nrow(res) == 0) {
    warning("No valid data points after filtering.")
    return(ggplot() + geom_text(aes(x = 0, y = 0, label = "No data")) + theme_void())
  }
  
  res$negLogP <- -log10(res$P.adj + 1e-10)
  
  # Define more descriptive labels
  up_label <- paste("Enriched in", base)
  down_label <- paste("Enriched in", other)
  ns_label <- "Not significant"
  
  res$Significance <- ns_label
  res$Significance[res$P.adj < padj_thresh & res$lfc > lfc_thresh] <- up_label
  res$Significance[res$P.adj < padj_thresh & res$lfc < -lfc_thresh] <- down_label
  
  up_count <- sum(res$Significance == up_label, na.rm = TRUE)
  down_count <- sum(res$Significance == down_label, na.rm = TRUE)
  total_count <- nrow(res)
  
  # Prepare labels for top taxa
  res$label <- ""
  sig_res <- res[res$Significance != ns_label, ]
  if (nrow(sig_res) > 0) {
    if (show_all_sig) {
      res$label[res$Significance != ns_label] <- res$Taxa[res$Significance != ns_label]
    } else {
      sig_res <- sig_res[order(abs(sig_res$lfc), decreasing = TRUE), ]
      sig_res <- sig_res[!duplicated(sig_res$Taxa), ]
      top_taxa <- head(sig_res, min(top_n, nrow(sig_res)))
      res$label[match(top_taxa$Taxa, res$Taxa)] <- top_taxa$Taxa
    }
  }
  
  # Modern color scheme with better contrast
  shape_values <- c(24, 21, 25)
  fill_values <- c("#E64B35", "#CCCCCC", "#4DBBD5")  # 更柔和的配色
  color_values <- c("#B03A2E", "#666666", "#2874A6")
  names(shape_values) <- names(fill_values) <- names(color_values) <- 
    c(up_label, ns_label, down_label)
  
  # Create enhanced ggplot
  p <- ggplot(res, aes(x = lfc, y = negLogP)) +
    # Add subtle background grid
    theme_bw(base_size = 12) +
    theme(
      panel.grid.major = element_line(color = "grey90", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", linewidth = 1),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, color = "grey40", size = 10),
      axis.title = element_text(face = "bold", size = 12),
      axis.text = element_text(color = "black", size = 10),
      legend.position = "right",
      legend.title = element_text(face = "bold", size = 11),
      legend.text = element_text(size = 10),
      legend.key.size = unit(1, "lines"),
      legend.background = element_rect(fill = "white", color = "grey80"),
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white")
    ) +
    # Add threshold lines with improved style
    geom_vline(xintercept = c(-lfc_thresh, lfc_thresh), 
               linetype = "dashed", color = "grey30", linewidth = 0.6, alpha = 0.7) +
    geom_hline(yintercept = -log10(padj_thresh), 
               linetype = "dashed", color = "grey30", linewidth = 0.6, alpha = 0.7) +
    # Add points with enhanced styling
    geom_point(aes(shape = Significance, fill = Significance),
               size = point_size, alpha = alpha, color = "black", stroke = 0.3) +
    scale_shape_manual(values = shape_values) +
    scale_fill_manual(values = fill_values) +
    scale_color_manual(values = color_values) +
    # Add labels with better positioning
    geom_text_repel(
      data = subset(res, label != ""),
      aes(label = label, color = Significance),
      size = font_size,
      max.overlaps = 25,
      box.padding = 0.6,
      point.padding = 0.3,
      segment.color = "grey50",
      segment.size = 0.3,
      segment.alpha = 0.6,
      min.segment.length = 0,
      force = 2,
      show.legend = FALSE,
      fontface = "italic"
    ) +
    # Enhanced axis labels
    labs(
      x = expression(bold(Log[2]~Fold~Change)),
      y = expression(bold(-Log[10]~FDR)),
      title = paste(base, "vs", other),
      subtitle = paste("Enriched:", base, "=", up_count, "|", 
                      other, "=", down_count, "| Total taxa =", total_count),
      fill = "Significance",
      shape = "Significance"
    ) +
    # Add subtle color to guide
    guides(
      fill = guide_legend(override.aes = list(size = 4, alpha = 1)),
      shape = guide_legend(override.aes = list(size = 4, alpha = 1))
    )
  
  # Save plots with higher quality
  filename <- paste0(output_prefix, "_", base, "_vs_", other)
  ggsave(paste0(filename, ".png"), plot = p, width = 8, height = 6, dpi = 600, bg = "white")
  ggsave(paste0(filename, ".pdf"), plot = p, width = 8, height = 6, device = cairo_pdf)
  
  return(p)
}

# 5. Generate and save enhanced volcano plots
for (comp in names(t_results)) {
  comparison <- strsplit(comp, "_vs_")[[1]]
  base <- comparison[1]
  other <- comparison[2]
  plot_volcano_label(t_results[[comp]], base, other, 
                     padj_thresh = 0.05, lfc_thresh = 0.3, 
                     output_prefix = "volcano_enhanced")
}

#A5合并到一张图中####
# 1. Load necessary libraries
library(microeco)
library(ggplot2)
library(ggrepel)
library(gridExtra)
library(grid)

# 2. Prepare the dataset for analysis
mt_sub <- mt$clone()

# Define the three pairwise comparisons
comparisons <- list(
  c("Tree", "Shrub"),
  c("Tree", "Grass"),
  c("Shrub", "Grass")
)

# Initialize a list to store the ANCOM-BC2 results
t_results <- list()

# 3. Perform pairwise differential abundance analysis using a loop
for (comp in comparisons) {
  mt_temp <- mt_sub$clone()
  mt_temp$sample_table <- mt_temp$sample_table[mt_temp$sample_table$Plant %in% comp, ]
  mt_temp$otu_table <- mt_temp$otu_table[, rownames(mt_temp$sample_table)]
  
  t_result <- trans_diff$new(
    dataset = mt_temp,
    method = "ancombc2",
    group = "Plant",
    taxa_level = "Species",
    filter_thres = 0.0000001
  )
  
  t_results[[paste(comp[1], comp[2], sep = "_vs_")]] <- t_result
}

# 4. Enhanced custom function to generate volcano plots (without saving individually)
plot_volcano_label <- function(trans_diff_obj, base, other, 
                               padj_thresh = 0.05, lfc_thresh = 0.3,
                               top_n = 10, show_all_sig = FALSE,
                               point_size = 1.8, alpha = 0.7, font_size = 2.5) {
  
  if (is.null(trans_diff_obj$res_diff)) {
    stop("trans_diff_obj must contain a res_diff data frame.")
  }
  
  res <- trans_diff_obj$res_diff
  res <- subset(res, !is.na(P.adj) & !is.na(lfc) & Factors != "(Intercept)")
  if (nrow(res) == 0) {
    warning("No valid data points after filtering.")
    return(ggplot() + geom_text(aes(x = 0, y = 0, label = "No data")) + theme_void())
  }
  
  res$negLogP <- -log10(res$P.adj + 1e-10)
  
  # Define more descriptive labels
  up_label <- paste("Enriched in", base)
  down_label <- paste("Enriched in", other)
  ns_label <- "Not significant"
  
  res$Significance <- ns_label
  res$Significance[res$P.adj < padj_thresh & res$lfc > lfc_thresh] <- up_label
  res$Significance[res$P.adj < padj_thresh & res$lfc < -lfc_thresh] <- down_label
  
  up_count <- sum(res$Significance == up_label, na.rm = TRUE)
  down_count <- sum(res$Significance == down_label, na.rm = TRUE)
  total_count <- nrow(res)
  
  # Function to extract genus and species names
  extract_genus_species <- function(taxa_string) {
    # Extract content between g__ and s__
    genus_match <- regmatches(taxa_string, regexpr("g__[^|;]+", taxa_string))
    species_match <- regmatches(taxa_string, regexpr("s__[^|;]+", taxa_string))
    
    if (length(genus_match) > 0 && length(species_match) > 0) {
      genus <- sub("g__", "", genus_match)
      species <- sub("s__", "", species_match)
      return(paste(genus, species))
    } else if (length(genus_match) > 0) {
      return(sub("g__", "", genus_match))
    } else {
      return(taxa_string)
    }
  }
  
  # Prepare labels for top taxa
  res$label <- ""
  sig_res <- res[res$Significance != ns_label, ]
  if (nrow(sig_res) > 0) {
    if (show_all_sig) {
      res$label[res$Significance != ns_label] <- sapply(res$Taxa[res$Significance != ns_label], extract_genus_species)
    } else {
      sig_res <- sig_res[order(abs(sig_res$lfc), decreasing = TRUE), ]
      sig_res <- sig_res[!duplicated(sig_res$Taxa), ]
      top_taxa <- head(sig_res, min(top_n, nrow(sig_res)))
      res$label[match(top_taxa$Taxa, res$Taxa)] <- sapply(top_taxa$Taxa, extract_genus_species)
    }
  }
  
  # Modern color scheme with better contrast
  shape_values <- c(24, 21, 25)
  fill_values <- c("#E64B35", "#CCCCCC", "#4DBBD5")
  color_values <- c("#B03A2E", "#666666", "#2874A6")
  names(shape_values) <- names(fill_values) <- names(color_values) <- 
    c(up_label, ns_label, down_label)
  
  # Create enhanced ggplot with compact theme for A5
  p <- ggplot(res, aes(x = lfc, y = negLogP)) +
    theme_bw(base_size = 9) +
    theme(
      panel.grid.major = element_line(color = "grey90", linewidth = 0.2),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", linewidth = 0.8),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 10),
      plot.subtitle = element_text(hjust = 0.5, color = "grey40", size = 7),
      axis.title = element_text(face = "bold", size = 9),
      axis.text = element_text(color = "black", size = 7),
      legend.position = "bottom",
      legend.title = element_text(face = "bold", size = 8),
      legend.text = element_text(size = 7),
      legend.key.size = unit(0.7, "lines"),
      legend.background = element_rect(fill = "white", color = "grey80"),
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white"),
      plot.margin = margin(5, 5, 5, 5)
    ) +
    geom_vline(xintercept = c(-lfc_thresh, lfc_thresh), 
               linetype = "dashed", color = "grey30", linewidth = 0.4, alpha = 0.7) +
    geom_hline(yintercept = -log10(padj_thresh), 
               linetype = "dashed", color = "grey30", linewidth = 0.4, alpha = 0.7) +
    geom_point(aes(shape = Significance, fill = Significance),
               size = point_size, alpha = alpha, color = "black", stroke = 0.2) +
    scale_shape_manual(values = shape_values) +
    scale_fill_manual(values = fill_values) +
    scale_color_manual(values = color_values) +
    geom_text_repel(
      data = subset(res, label != ""),
      aes(label = label, color = Significance),
      size = font_size,
      max.overlaps = 20,
      box.padding = 0.3,
      point.padding = 0.2,
      segment.color = "grey50",
      segment.size = 0.2,
      segment.alpha = 0.5,
      min.segment.length = 0,
      force = 1.5,
      show.legend = FALSE,
      fontface = "italic"
    ) +
    labs(
      x = expression(bold(Log[2]~FC)),
      y = expression(bold(-Log[10]~FDR)),
      title = paste(base, "vs", other),
      subtitle = paste(base, "=", up_count, "|", other, "=", down_count),
      fill = "Significance",
      shape = "Significance"
    ) +
    guides(
      fill = guide_legend(override.aes = list(size = 3, alpha = 1), nrow = 1),
      shape = guide_legend(override.aes = list(size = 3, alpha = 1), nrow = 1)
    )
  
  return(p)
}

# 5. Generate all three volcano plots
plot_list <- list()
for (comp in names(t_results)) {
  comparison <- strsplit(comp, "_vs_")[[1]]
  base <- comparison[1]
  other <- comparison[2]
  plot_list[[comp]] <- plot_volcano_label(t_results[[comp]], base, other, 
                                          padj_thresh = 0.05, lfc_thresh = 0.3, 
                                          top_n = 10)
}

# 6. Combine plots into one row on A5 paper
# A5 dimensions: 148mm x 210mm (5.83 x 8.27 inches) in landscape becomes 210mm x 148mm
combined_plot <- grid.arrange(
  grobs = plot_list,
  ncol = 3,
  nrow = 1
)

# 7. Save combined plot to A5 landscape
ggsave("volcano_combined_A5_landscape.png", 
       plot = combined_plot, 
       width = 210, height = 148, units = "mm", 
       dpi = 600, bg = "white")

ggsave("volcano_combined_A5_landscape.pdf", 
       plot = combined_plot, 
       width = 210, height = 148, units = "mm", 
       device = cairo_pdf)

print("Combined volcano plots saved as A5 landscape (210mm x 148mm)")
##########################################################
##########################################################
################-------Result2----------##################
##########################################################
###############--------Health risk-------#################
#2.venn####
tmp <- mt$merge_samples("Risk1")
t13 <- trans_venn$new(tmp, ratio = "seqratio")
g9<-t13$plot_venn()
g9
ggsave("2.venn_Risk1.pdf", g9, width = 16, height = 10)
ggsave("2.venn_Risk1.png", g9, width = 16, height = 10)
#2.a diversity####
t14 <- trans_alpha$new(dataset = mt, group = "Risk1")
t14$cal_diff(method = "anova", formula = "Risk1")
head(t14$res_diff)
t14$cal_diff(method = "wilcox")
t14$cal_diff(method = "anova")
#p1<-t14$plot_alpha(measure = "Fish", shape = "Risk1", add = "jitter", y_start = 0.1, y_increase = 0.1)
#p2<-t14$plot_alpha(measure = "ACE", shape = "Risk1", add = "jitter", y_start = 0.1, y_increase = 0.1)
p3<-t14$plot_alpha(measure = "Shannon", shape = "Risk1", add = "jitter", y_start = 0.1, y_increase = 0.1)
p4<-t14$plot_alpha(measure = "Simpson", shape = "Risk1", add = "jitter", y_start = 0.1, y_increase = 0.1)
combined_plot <- ggarrange(p3, p4, 
                           labels = c("A", "B"), # ????????????
                           ncol = 2, nrow = ) # ??????????????????
combined_plot
ggsave("2.1 a_diversity_Risk1.pdf", combined_plot, width = 16, height = 10)
ggsave("2.1 a_diversity_Risk1.png", combined_plot, width = 16, height = 10)
#2.PCoA b diversity####
library(microeco)
library(magrittr)
library(ggplot2)
library(aplot)
# Clone dataset and perform PCoA
dataset <- clone(mt)
t1 <- trans_beta$new(dataset = dataset, group = "Risk1", measure = "bray")
t1$cal_ordination(method = "PCoA")
# Extract axis scores and perform differential testing
tmp <- t1$res_ordination$scores
t2 <- trans_env$new(dataset = dataset, add_data = tmp[, 1:2])
t2$cal_diff(group = "Risk1", method = "anova")
# Plot PCoA and differential results
p1 <- t1$plot_ordination(plot_color = "Risk1", plot_shape = "Risk1", 
                         plot_type = c("point", "chull")) +
  theme_bw() +  # Use black and white theme
  theme(panel.grid.major = element_blank(),  # Remove major grid lines
        panel.grid.minor = element_blank(),  # Remove minor grid lines
        panel.background = element_blank()) +  # Remove panel background color
  geom_vline(xintercept = 0, linetype = 2) + 
  geom_hline(yintercept = 0, linetype = 2)
p1
#p1 <- t1$plot_ordination(plot_color = "Risk1", plot_shape = "Risk1", plot_type = c("point", "ellipse"))
p2 <- t2$plot_diff(measure = "PCo1", add_sig = TRUE) + theme_bw() + coord_flip() +
  theme(legend.position = "none", axis.title.x = element_blank(), axis.text.y = element_blank(),
        panel.grid.major = element_blank(),  # Remove major grid lines
        panel.grid.minor = element_blank(),  # Remove minor grid lines
        panel.background = element_blank())
p3 <- t2$plot_diff(measure = "PCo2", add_sig = TRUE) + theme_bw() +
  theme(legend.position = "none", axis.title.y = element_blank(), axis.text.x = element_blank(),
        panel.grid.major = element_blank(),  # Remove major grid lines
        panel.grid.minor = element_blank(),  # Remove minor grid lines
        panel.background = element_blank())
# Combine plots and set limits
g <- p1 %>% insert_top(p2, height = 0.2) %>% insert_right(p3, width = 0.2)
x_lim <- range(tmp[, 1]) * 1.2
y_lim <- range(tmp[, 2]) * 1.2
# Apply limits and finalize the plot
p1 <- p1 + scale_y_continuous(limits = y_lim, expand = c(0, 0)) +
  scale_x_continuous(limits = x_lim, expand = c(0, 0))
p2 <- p2 + scale_y_continuous(limits = x_lim, expand = c(0, 0)) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
p3 <- p3 + scale_y_continuous(limits = y_lim, expand = c(0, 0)) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
# Final display of combined plot
g1 <- p1 %>% insert_top(p2, height = 0.2) %>% insert_right(p3, width = 0.2)
g1
# save g to computer
ggsave("2.2 β_diversity_PCoA_Risk1.pdf", g1, width = 5, height= 4)
ggsave("2.2 β_diversity_PCoA_Risk1.png", g1, width = 5, height= 4)
t1$cal_anosim(group = "Risk1")
t1$res_anosim
t1$cal_anosim(group = "Risk1", paired = TRUE)
t1$res_anosim
t1 <- trans_beta$new(dataset = dataset, group = "Risk1", measure = "bray")
# calculate and plot sample distances within groups
t1$cal_group_distance(within_group = TRUE)
# return t1$res_group_distance
# perform Wilcoxon Rank Sum and Signed Rank Tests
t1$cal_group_distance_diff(method = "wilcox")
# plot_group_order parameter can be used to adjust orders in x axis
g2<-t1$plot_group_distance(add = "mean")
g2
ggsave("2.3 β_diversity_box_Risk1.pdf", g2, width = 5, height= 4)
ggsave("2.3 β_diversity_box_Risk1.png", g2, width = 5, height= 4)
tmp <- clone(mt)
tmp$sample_table %<>% subset(Risk1%in% c("1.Low.risk","2.Moderate.risk","3.High.risk"))
tmp$tidy_dataset()
t1 <- trans_beta$new(dataset = tmp, group = "Risk1")
g10 <- t1$plot_clustering(group = "Risk1", replace_name = c("Risk1")) 
g10
ggsave("2.4 distence_Risk1.pdf", g10, width = 16, height= 10)
ggsave("2.4 distence_Risk1.png", g10, width = 16, height= 10)
#2.Abundance####
#Fig.4a Bacteria Phylum level####
# 使用 trans_abund 计算丰度，按Phylum层级、分组求平均
t1 <- trans_abund$new(dataset = mt, taxrank = "Phylum", ntaxa = 10, groupmean = "Risk1")
g7 <- t1$plot_bar(others_color = "grey70", legend_text_italic = FALSE)
g7 + theme_classic() + theme(axis.title.y = element_text(size = 18))
ggsave("2.0 Phylum10_barplot_Risk1.png", g7, width = 3, height = 4)
ggsave("2.0 Phylum10_barplot_Risk1.pdf", g7, width = 3, height = 4)
#Fig.4a donut and radar charts####
t1 <- trans_abund$new(dataset = mt, taxrank = "Phylum", ntaxa = 10, groupmean = "Risk1")
t1$plot_donut(label = FALSE)
g7 <-t1$plot_donut(label = TRUE)
g7
ggsave("2.0 Phylum10_donutplot_Risk1.png", g7, width = 5, height = 4)
ggsave("2.0 Phylum10_donutplot_Risk1.pdf", g7, width = 5, height = 4)
#Fig.5a Bacteria Class level####
#Fig.5a donut and radar charts####
t1 <- trans_abund$new(dataset = mt, taxrank = "Class", ntaxa = 10, groupmean = "Risk1")
t1$plot_donut(label = FALSE)
g7 <-t1$plot_donut(label = TRUE)
g7
ggsave("2.0 Class10_donutplot_Risk1.png", g7, width = 5, height = 4)
ggsave("2.0 Class10_donutplot_Risk1.pdf", g7, width = 5, height = 4)
###############-----------diff----------##################
#2. diff####
#LDA
t15 <- trans_diff$new(
  dataset = mt, 
  method = "lefse", 
  group = "Risk1", 
  alpha = 0.05, 
  p_adjust_method = "none"  # 添加这一行，禁用 P 值校正
)
# see t1$res_diff for the result
# From v0.8.0, threshold is used for the LDA score selection.
t15$plot_diff_bar(threshold = 1)
# we show 20 taxa with the highest LDA (log10)
# 注意：group_order 必须用向量 c() 包裹，且确保名称与 dataset 中的完全一致
g10 <- t15$plot_diff_bar(
  use_number = 1:30, 
  width = 0.8, 
  group_order = c("1.Low.risk", "2.Moderate.risk", "3.High.risk")
)
# 查看图形
print(g10)
ggsave("2.5 Bacteria_LDA.pdf", g10, width = 16, height= 10)
ggsave("2.5 Bacteria_LDA.png", g10, width = 16, height= 10)
# show part of the table
t15$res_diff[1:5, c(1, 3, 4, 6)]
t15$plot_diff_abund(use_number = 1:30)
t15$plot_diff_abund(fill = "Risk1", alpha = 0.05, add_sig = FALSE)
t15$plot_diff_abund(group_order = c("Tree","Shrub","Grass"))
t15$plot_diff_abund(coord_flip = FALSE)
t15$plot_diff_abund(plot_type = "errorbar")
t15$plot_diff_abund(plot_type = "barerrorbar", coord_flip = FALSE)
t15$plot_diff_abund(plot_type = "ggviolin", coord_flip = FALSE)
g12=t15$plot_diff_abund(plot_type = "barerrorbar", errorbar_addpoint = FALSE, errorbar_color_black = TRUE, plot_SE = TRUE)
g12
# Now we can see that more taxa names appear in the tree
ggsave("2.6 Bacteria_diff.pdf", g12, width = 16, height= 10)
ggsave("2.6 Bacteria_diff.png", g12, width = 16, height= 10)

#Fig.4b anova Phylum####
unique(merged_df$Risk1)
library(microeco)
library(dplyr)
library(ggplot2)
library(cowplot)
library(reshape2)

# ==========================================
# 1. 差异分析与数据导出
# ==========================================
t16 <- trans_diff$new(dataset = mt, method = "anova", group = "Risk1", 
                      taxa_level = "Phylum", filter_thres = 0.0000001)

# 统一设置分组顺序
groups_vec <- c("1.Low.risk", "2.Moderate.risk", "3.High.risk")
t16$group_order <- groups_vec

# 导出原始结果
write.csv(t16$res_diff, "anova_result_Phylum.csv", row.names = FALSE)
write.csv(t16$res_abund, "abundance_table_Phylum.csv", row.names = TRUE)

# ==========================================
# 2. 数据合并与格式转化
# ==========================================
abundance_data <- t16$res_abund
anova_data <- t16$res_diff

# 合并丰度与显著性结果
# 注意：microeco 结果中丰度表的组名通常是 'Risk1'，差异表是 'Group'
merged_df <- merge(abundance_data, anova_data, 
                   by.x = c("Taxa", "Risk1"), 
                   by.y = c("Taxa", "Group"), 
                   all.x = TRUE)

# 核心优化：确保 Risk1 列是因子且顺序正确
merged_df$Risk1 <- factor(merged_df$Risk1, levels = groups_vec)

# 筛选具有显著性差异的分类单元 (Letter 不同)
sig_taxa_list <- merged_df %>%
  group_by(Taxa) %>%
  summarise(n_letters = n_distinct(Letter, na.rm = TRUE), .groups = 'drop') %>%
  filter(n_letters > 1) %>%
  pull(Taxa)

# 准备绘图数据
plot_df <- merged_df %>%
  filter(Taxa %in% sig_taxa_list) %>%
  mutate(Taxa_clean = gsub(".*p__", "", Taxa)) # 优化：正则表达式提取门名

# 计算组间最大差异和显著性星级
diff_df <- plot_df %>%
  group_by(Taxa, Taxa_clean) %>%
  summarise(
    max_mean = max(Mean),
    min_mean = min(Mean),
    diff = max_mean - min_mean,
    se_pooled = sqrt(mean(SE^2, na.rm = TRUE)),
    ci_low = diff - 1.96 * se_pooled,
    ci_high = diff + 1.96 * se_pooled,
    n_letters = n_distinct(Letter),
    .groups = 'drop'
  ) %>%
  mutate(stars = case_when(n_letters >= 3 ~ "***", n_letters == 2 ~ "**", TRUE ~ "*"))

# 排序
taxa_order <- diff_df$Taxa_clean[order(diff_df$diff, decreasing = TRUE)]
plot_df$Taxa_clean <- factor(plot_df$Taxa_clean, levels = taxa_order)
diff_df$Taxa_clean <- factor(diff_df$Taxa_clean, levels = taxa_order)
# ==========================================
# 3. 优化可视化：添加 abc 显著性标记
# ==========================================

# 计算每个柱子顶端的位置（Mean + SE）用于放置字母
plot_df <- plot_df %>%
  mutate(y_pos = Mean * 100 + (SE * 100))

# P1: 左侧比例图 - 增加字母标注
p1 <- ggplot(plot_df, aes(x = Taxa_clean, y = Mean * 100, fill = Risk1)) +
  # 使用 position_dodge 确保柱子和字母是对齐的
  geom_col(position = position_dodge(width = 0.8), width = 0.7, color = "white", size = 0.1) +
  geom_errorbar(aes(ymin = (Mean - SE) * 100, ymax = (Mean + SE) * 100), 
                position = position_dodge(width = 0.8), width = 0.3) +
  # 核心添加：显著性字母
  geom_text(aes(y = y_pos, label = Letter), 
            position = position_dodge(width = 0.8), 
            vjust = -0.5, size = 3.5, color = "black") +
  scale_fill_manual(
    values = c("3.High.risk" = "#D73027", "2.Moderate.risk" = "#FDB863", "1.Low.risk" = "#4575B4")
  ) +
  coord_flip() + # 翻转坐标轴，使物种名在 Y 轴
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) + # 给字母留出顶部空间
  labs(y = "Proportions (%)", x = "Phylum", fill = "Risk1 Type") +
  theme_minimal() +
  theme(
    axis.text.y = element_text(size = 10, face = "italic", color = "black"),
    panel.grid.major.y = element_blank(),
    legend.position = "top"
  )

# P2 的修改：建议将星级改为具体的 P 值描述或保留，与 P1 呼应
p2 <- ggplot(diff_df, aes(x = diff * 100, y = Taxa_clean)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  geom_errorbarh(aes(xmin = ci_low * 100, xmax = ci_high * 100), height = 0.3, color = "black") +
  geom_point(aes(color = "Diff"), size = 2.5) +
  scale_color_manual(values = c("Diff" = "#D73027")) +
  labs(x = "Max Difference (%)", y = "") +
  theme_minimal() +
  theme(
    axis.text.y = element_blank(),
    panel.grid.major.y = element_blank(),
    legend.position = "none"
  )

# 组合图
final_plot <- plot_grid(p1, p2, align = 'h', rel_widths = c(1.8, 1))
final_plot
# 保存
ggsave("Fig4b_Phylum_ANOVA_with_Letters.pdf", final_plot, width = 12, height = 7)

#Fig.5b anova Class####
unique(merged_df$Risk1)
library(microeco)
library(dplyr)
library(ggplot2)
library(cowplot)
library(reshape2)

# ==========================================
# 1. 差异分析与数据导出
# ==========================================
t16 <- trans_diff$new(dataset = mt, method = "anova", group = "Risk1", 
                      taxa_level = "Class", filter_thres = 0.0000001)

# 统一设置分组顺序
groups_vec <- c("1.Low.risk", "2.Moderate.risk", "3.High.risk")
t16$group_order <- groups_vec
# 导出原始结果
write.csv(t16$res_diff, "anova_result_Class.csv", row.names = FALSE)
write.csv(t16$res_abund, "abundance_table_Class.csv", row.names = TRUE)

# ==========================================
# 2. 数据合并与格式转化
# ==========================================
abundance_data <- t16$res_abund
anova_data <- t16$res_diff

# 合并丰度与显著性结果
# 注意：microeco 结果中丰度表的组名通常是 'Risk1'，差异表是 'Group'
merged_df <- merge(abundance_data, anova_data, 
                   by.x = c("Taxa", "Risk1"), 
                   by.y = c("Taxa", "Group"), 
                   all.x = TRUE)

# 核心优化：确保 Risk1 列是因子且顺序正确
merged_df$Risk1 <- factor(merged_df$Risk1, levels = groups_vec)

# 筛选具有显著性差异的分类单元 (Letter 不同)
sig_taxa_list <- merged_df %>%
  group_by(Taxa) %>%
  summarise(n_letters = n_distinct(Letter, na.rm = TRUE), .groups = 'drop') %>%
  filter(n_letters > 1) %>%
  pull(Taxa)

# 准备绘图数据
plot_df <- merged_df %>%
  filter(Taxa %in% sig_taxa_list) %>%
  mutate(Taxa_clean = gsub(".*p__", "", Taxa)) # 优化：正则表达式提取门名

# 计算组间最大差异和显著性星级
diff_df <- plot_df %>%
  group_by(Taxa, Taxa_clean) %>%
  summarise(
    max_mean = max(Mean),
    min_mean = min(Mean),
    diff = max_mean - min_mean,
    se_pooled = sqrt(mean(SE^2, na.rm = TRUE)),
    ci_low = diff - 1.96 * se_pooled,
    ci_high = diff + 1.96 * se_pooled,
    n_letters = n_distinct(Letter),
    .groups = 'drop'
  ) %>%
  mutate(stars = case_when(n_letters >= 3 ~ "***", n_letters == 2 ~ "**", TRUE ~ "*"))

# 排序
taxa_order <- diff_df$Taxa_clean[order(diff_df$diff, decreasing = TRUE)]
plot_df$Taxa_clean <- factor(plot_df$Taxa_clean, levels = taxa_order)
diff_df$Taxa_clean <- factor(diff_df$Taxa_clean, levels = taxa_order)
# ==========================================
# 3. 优化可视化：添加 abc 显著性标记
# ==========================================

# 计算每个柱子顶端的位置（Mean + SE）用于放置字母
plot_df <- plot_df %>%
  mutate(y_pos = Mean * 100 + (SE * 100))

# P1: 左侧比例图 - 增加字母标注
p1 <- ggplot(plot_df, aes(x = Taxa_clean, y = Mean * 100, fill = Risk1)) +
  # 使用 position_dodge 确保柱子和字母是对齐的
  geom_col(position = position_dodge(width = 0.8), width = 0.7, color = "white", size = 0.1) +
  geom_errorbar(aes(ymin = (Mean - SE) * 100, ymax = (Mean + SE) * 100), 
                position = position_dodge(width = 0.8), width = 0.3) +
  # 核心添加：显著性字母
  geom_text(aes(y = y_pos, label = Letter), 
            position = position_dodge(width = 0.8), 
            vjust = -0.5, size = 3.5, color = "black") +
  scale_fill_manual(
    values = c("3.High.risk" = "#D73027", "2.Moderate.risk" = "#FDB863", "1.Low.risk" = "#4575B4")
  ) +
  coord_flip() + # 翻转坐标轴，使物种名在 Y 轴
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) + # 给字母留出顶部空间
  labs(y = "Proportions (%)", x = "Class", fill = "Risk1 Type") +
  theme_minimal() +
  theme(
    axis.text.y = element_text(size = 10, face = "italic", color = "black"),
    panel.grid.major.y = element_blank(),
    legend.position = "top"
  )

# P2 的修改：建议将星级改为具体的 P 值描述或保留，与 P1 呼应
p2 <- ggplot(diff_df, aes(x = diff * 100, y = Taxa_clean)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  geom_errorbarh(aes(xmin = ci_low * 100, xmax = ci_high * 100), height = 0.3, color = "black") +
  geom_point(aes(color = "Diff"), size = 2.5) +
  scale_color_manual(values = c("Diff" = "#D73027")) +
  labs(x = "Max Difference (%)", y = "") +
  theme_minimal() +
  theme(
    axis.text.y = element_blank(),
    panel.grid.major.y = element_blank(),
    legend.position = "none"
  )

# 组合图
final_plot <- plot_grid(p1, p2, align = 'h', rel_widths = c(1.8, 1))
final_plot
# 保存
ggsave("Fig4b_Class_ANOVA_with_Letters.pdf", final_plot, width = 12, height = 7)


#Fig.5b anova Species####
unique(merged_df$Risk1)
library(microeco)
library(dplyr)
library(ggplot2)
library(cowplot)
library(reshape2)

# ==========================================
# 1. 差异分析与数据导出
# ==========================================
t16 <- trans_diff$new(dataset = mt, method = "anova", group = "Risk1", 
                      taxa_level = "Species", filter_thres = 0.0000001)

# 统一设置分组顺序
groups_vec <- c("1.Low.risk", "2.Moderate.risk", "3.High.risk")
t16$group_order <- groups_vec

# 导出原始结果
write.csv(t16$res_diff, "anova_result_Species.csv", row.names = FALSE)
write.csv(t16$res_abund, "abundance_table_Species.csv", row.names = TRUE)

# ==========================================
# 2. 数据合并与格式转化
# ==========================================
abundance_data <- t16$res_abund
anova_data <- t16$res_diff

# 合并丰度与显著性结果
# 注意：microeco 结果中丰度表的组名通常是 'Risk1'，差异表是 'Group'
merged_df <- merge(abundance_data, anova_data, 
                   by.x = c("Taxa", "Risk1"), 
                   by.y = c("Taxa", "Group"), 
                   all.x = TRUE)

# 核心优化：确保 Risk1 列是因子且顺序正确
merged_df$Risk1 <- factor(merged_df$Risk1, levels = groups_vec)

# 筛选具有显著性差异的分类单元 (Letter 不同)
sig_taxa_list <- merged_df %>%
  group_by(Taxa) %>%
  summarise(n_letters = n_distinct(Letter, na.rm = TRUE), .groups = 'drop') %>%
  filter(n_letters > 1) %>%
  pull(Taxa)

# 准备绘图数据
plot_df <- merged_df %>%
  filter(Taxa %in% sig_taxa_list) %>%
  mutate(Taxa_clean = gsub(".*p__", "", Taxa)) # 优化：正则表达式提取门名

# 计算组间最大差异和显著性星级
diff_df <- plot_df %>%
  group_by(Taxa, Taxa_clean) %>%
  summarise(
    max_mean = max(Mean),
    min_mean = min(Mean),
    diff = max_mean - min_mean,
    se_pooled = sqrt(mean(SE^2, na.rm = TRUE)),
    ci_low = diff - 1.96 * se_pooled,
    ci_high = diff + 1.96 * se_pooled,
    n_letters = n_distinct(Letter),
    .groups = 'drop'
  ) %>%
  mutate(stars = case_when(n_letters >= 3 ~ "***", n_letters == 2 ~ "**", TRUE ~ "*"))

# 排序
taxa_order <- diff_df$Taxa_clean[order(diff_df$diff, decreasing = TRUE)]
plot_df$Taxa_clean <- factor(plot_df$Taxa_clean, levels = taxa_order)
diff_df$Taxa_clean <- factor(diff_df$Taxa_clean, levels = taxa_order)
# ==========================================
# 3. 优化可视化：添加 abc 显著性标记
# ==========================================

# 计算每个柱子顶端的位置（Mean + SE）用于放置字母
plot_df <- plot_df %>%
  mutate(y_pos = Mean * 100 + (SE * 100))

# P1: 左侧比例图 - 增加字母标注
p1 <- ggplot(plot_df, aes(x = Taxa_clean, y = Mean * 100, fill = Risk1)) +
  # 使用 position_dodge 确保柱子和字母是对齐的
  geom_col(position = position_dodge(width = 0.8), width = 0.7, color = "white", size = 0.1) +
  geom_errorbar(aes(ymin = (Mean - SE) * 100, ymax = (Mean + SE) * 100), 
                position = position_dodge(width = 0.8), width = 0.3) +
  # 核心添加：显著性字母
  geom_text(aes(y = y_pos, label = Letter), 
            position = position_dodge(width = 0.8), 
            vjust = -0.5, size = 3.5, color = "black") +
  scale_fill_manual(
    values = c("3.High.risk" = "#D73027", "2.Moderate.risk" = "#FDB863", "1.Low.risk" = "#4575B4")
  ) +
  coord_flip() + # 翻转坐标轴，使物种名在 Y 轴
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) + # 给字母留出顶部空间
  labs(y = "Proportions (%)", x = "Species", fill = "Risk1 Type") +
  theme_minimal() +
  theme(
    axis.text.y = element_text(size = 10, face = "italic", color = "black"),
    panel.grid.major.y = element_blank(),
    legend.position = "top"
  )

# P2 的修改：建议将星级改为具体的 P 值描述或保留，与 P1 呼应
p2 <- ggplot(diff_df, aes(x = diff * 100, y = Taxa_clean)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  geom_errorbarh(aes(xmin = ci_low * 100, xmax = ci_high * 100), height = 0.3, color = "black") +
  geom_point(aes(color = "Diff"), size = 2.5) +
  scale_color_manual(values = c("Diff" = "#D73027")) +
  labs(x = "Max Difference (%)", y = "") +
  theme_minimal() +
  theme(
    axis.text.y = element_blank(),
    panel.grid.major.y = element_blank(),
    legend.position = "none"
  )

# 组合图
final_plot <- plot_grid(p1, p2, align = 'h', rel_widths = c(1.8, 1))
final_plot
# 保存
ggsave("Fig4b_Species_ANOVA_with_Letters.pdf", final_plot, width = 12, height = 7)


#Fig.6a&b&c Bacteria ancombc2批量进行两两比较全部注释（美化版）####
# 1. Load necessary libraries
library(microeco)
library(ggplot2)
library(ggrepel)

# 2. Prepare the dataset for analysis
mt_sub <- mt$clone()

# Define the three pairwise comparisons
comparisons <- list(
  c("1.Low.risk", "2.Moderate.risk"), 
  c("2.Moderate.risk", "3.High.risk"), 
  c("1.Low.risk", "3.High.risk")
)

# Initialize a list to store the ANCOM-BC2 results
t_results <- list()

# 3. Perform pairwise differential abundance analysis using a loop
for (comp in comparisons) {
  mt_temp <- mt_sub$clone()
  mt_temp$sample_table <- mt_temp$sample_table[mt_temp$sample_table$Risk1 %in% comp, ]
  mt_temp$otu_table <- mt_temp$otu_table[, rownames(mt_temp$sample_table)]
  
  t_result <- trans_diff$new(
    dataset = mt_temp,
    method = "ancombc2",
    group = "Risk1",
    taxa_level = "Species",
    filter_thres = 0.0000001
  )
  
  t_results[[paste(comp[1], comp[2], sep = "_vs_")]] <- t_result
}

# 4. Enhanced custom function to generate beautiful volcano plots
plot_volcano_label <- function(trans_diff_obj, base, other, 
                               padj_thresh = 0.05, lfc_thresh = 0.3,
                               top_n = 15, show_all_sig = FALSE,
                               point_size = 2.5, alpha = 0.7, font_size = 3.5,
                               output_prefix = "volcano") {
  
  if (is.null(trans_diff_obj$res_diff)) {
    stop("trans_diff_obj must contain a res_diff data frame.")
  }
  
  res <- trans_diff_obj$res_diff
  res <- subset(res, !is.na(P.adj) & !is.na(lfc) & Factors != "(Intercept)")
  if (nrow(res) == 0) {
    warning("No valid data points after filtering.")
    return(ggplot() + geom_text(aes(x = 0, y = 0, label = "No data")) + theme_void())
  }
  
  res$negLogP <- -log10(res$P.adj + 1e-10)
  
  # Define more descriptive labels
  up_label <- paste("Enriched in", base)
  down_label <- paste("Enriched in", other)
  ns_label <- "Not significant"
  
  res$Significance <- ns_label
  res$Significance[res$P.adj < padj_thresh & res$lfc > lfc_thresh] <- down_label  # sign fix 20261230: CSAI lfc > 0 = other (right, non-reference) group
  res$Significance[res$P.adj < padj_thresh & res$lfc < -lfc_thresh] <- up_label  # sign fix 20261230: CSAI lfc < 0 = base (left, reference) group
  
  up_count <- sum(res$Significance == up_label, na.rm = TRUE)
  down_count <- sum(res$Significance == down_label, na.rm = TRUE)
  total_count <- nrow(res)
  
  # Prepare labels for top taxa
  res$label <- ""
  sig_res <- res[res$Significance != ns_label, ]
  if (nrow(sig_res) > 0) {
    if (show_all_sig) {
      res$label[res$Significance != ns_label] <- res$Taxa[res$Significance != ns_label]
    } else {
      sig_res <- sig_res[order(abs(sig_res$lfc), decreasing = TRUE), ]
      sig_res <- sig_res[!duplicated(sig_res$Taxa), ]
      top_taxa <- head(sig_res, min(top_n, nrow(sig_res)))
      res$label[match(top_taxa$Taxa, res$Taxa)] <- top_taxa$Taxa
    }
  }
  
  # Modern color scheme with better contrast
  shape_values <- c(24, 21, 25)
  fill_values <- c("#E64B35", "#CCCCCC", "#4DBBD5")  # 更柔和的配色
  color_values <- c("#B03A2E", "#666666", "#2874A6")
  names(shape_values) <- names(fill_values) <- names(color_values) <- 
    c(up_label, ns_label, down_label)
  
  # Create enhanced ggplot
  p <- ggplot(res, aes(x = lfc, y = negLogP)) +
    # Add subtle background grid
    theme_bw(base_size = 12) +
    theme(
      panel.grid.major = element_line(color = "grey90", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", linewidth = 1),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, color = "grey40", size = 10),
      axis.title = element_text(face = "bold", size = 12),
      axis.text = element_text(color = "black", size = 10),
      legend.position = "right",
      legend.title = element_text(face = "bold", size = 11),
      legend.text = element_text(size = 10),
      legend.key.size = unit(1, "lines"),
      legend.background = element_rect(fill = "white", color = "grey80"),
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white")
    ) +
    # Add threshold lines with improved style
    geom_vline(xintercept = c(-lfc_thresh, lfc_thresh), 
               linetype = "dashed", color = "grey30", linewidth = 0.6, alpha = 0.7) +
    geom_hline(yintercept = -log10(padj_thresh), 
               linetype = "dashed", color = "grey30", linewidth = 0.6, alpha = 0.7) +
    # Add points with enhanced styling
    geom_point(aes(shape = Significance, fill = Significance),
               size = point_size, alpha = alpha, color = "black", stroke = 0.3) +
    scale_shape_manual(values = shape_values) +
    scale_fill_manual(values = fill_values) +
    scale_color_manual(values = color_values) +
    # Add labels with better positioning
    geom_text_repel(
      data = subset(res, label != ""),
      aes(label = label, color = Significance),
      size = font_size,
      max.overlaps = 25,
      box.padding = 0.6,
      point.padding = 0.3,
      segment.color = "grey50",
      segment.size = 0.3,
      segment.alpha = 0.6,
      min.segment.length = 0,
      force = 2,
      show.legend = FALSE,
      fontface = "italic"
    ) +
    # Enhanced axis labels
    labs(
      x = expression(bold(Log[2]~Fold~Change)),
      y = expression(bold(-Log[10]~FDR)),
      title = paste(base, "vs", other),
      subtitle = paste("Enriched:", base, "=", up_count, "|", 
                       other, "=", down_count, "| Total taxa =", total_count),
      fill = "Significance",
      shape = "Significance"
    ) +
    # Add subtle color to guide
    guides(
      fill = guide_legend(override.aes = list(size = 4, alpha = 1)),
      shape = guide_legend(override.aes = list(size = 4, alpha = 1))
    )
  
  # Save plots with higher quality
  filename <- paste0(output_prefix, "_", base, "_vs_", other)
  ggsave(paste0(filename, ".png"), plot = p, width = 8, height = 6, dpi = 600, bg = "white")
  ggsave(paste0(filename, ".pdf"), plot = p, width = 8, height = 6, device = cairo_pdf)
  
  return(p)
}

# 5. Generate and save enhanced volcano plots
for (comp in names(t_results)) {
  comparison <- strsplit(comp, "_vs_")[[1]]
  base <- comparison[1]
  other <- comparison[2]
  plot_volcano_label(t_results[[comp]], base, other, 
                     padj_thresh = 0.05, lfc_thresh = 0.3, 
                     output_prefix = "volcano_enhanced")
}

# Plant A5合并到一张图中####
# 1. Load necessary libraries
library(microeco)
library(ggplot2)
library(ggrepel)
library(gridExtra)
library(grid)

# 2. Prepare the dataset for analysis
mt_sub <- mt$clone()

# Define the three pairwise comparisons
comparisons <- list(
  c("Tree", "Shrub"),
  c("Tree", "Grass"),
  c("Shrub", "Grass")
)

# Initialize a list to store the ANCOM-BC2 results
t_results <- list()

# 3. Perform pairwise differential abundance analysis using a loop
for (comp in comparisons) {
  mt_temp <- mt_sub$clone()
  mt_temp$sample_table <- mt_temp$sample_table[mt_temp$sample_table$Plant %in% comp, ]
  mt_temp$otu_table <- mt_temp$otu_table[, rownames(mt_temp$sample_table)]
  
  t_result <- trans_diff$new(
    dataset = mt_temp,
    method = "ancombc2",
    group = "Plant",
    taxa_level = "Species",
    filter_thres = 0.0000001
  )
  
  t_results[[paste(comp[1], comp[2], sep = "_vs_")]] <- t_result
}

# 4. Enhanced custom function to generate volcano plots (without saving individually)
plot_volcano_label <- function(trans_diff_obj, base, other, 
                               padj_thresh = 0.05, lfc_thresh = 0.3,
                               top_n = 10, show_all_sig = FALSE,
                               point_size = 1.8, alpha = 0.7, font_size = 2.5) {
  
  if (is.null(trans_diff_obj$res_diff)) {
    stop("trans_diff_obj must contain a res_diff data frame.")
  }
  
  res <- trans_diff_obj$res_diff
  res <- subset(res, !is.na(P.adj) & !is.na(lfc) & Factors != "(Intercept)")
  if (nrow(res) == 0) {
    warning("No valid data points after filtering.")
    return(ggplot() + geom_text(aes(x = 0, y = 0, label = "No data")) + theme_void())
  }
  
  res$negLogP <- -log10(res$P.adj + 1e-10)
  
  # Define more descriptive labels
  up_label <- paste("Enriched in", base)
  down_label <- paste("Enriched in", other)
  ns_label <- "Not significant"
  
  res$Significance <- ns_label
  res$Significance[res$P.adj < padj_thresh & res$lfc > lfc_thresh] <- up_label
  res$Significance[res$P.adj < padj_thresh & res$lfc < -lfc_thresh] <- down_label
  
  up_count <- sum(res$Significance == up_label, na.rm = TRUE)
  down_count <- sum(res$Significance == down_label, na.rm = TRUE)
  total_count <- nrow(res)
  
  # Function to extract genus and species names
  extract_genus_species <- function(taxa_string) {
    # Extract content between g__ and s__
    genus_match <- regmatches(taxa_string, regexpr("g__[^|;]+", taxa_string))
    species_match <- regmatches(taxa_string, regexpr("s__[^|;]+", taxa_string))
    
    if (length(genus_match) > 0 && length(species_match) > 0) {
      genus <- sub("g__", "", genus_match)
      species <- sub("s__", "", species_match)
      return(paste(genus, species))
    } else if (length(genus_match) > 0) {
      return(sub("g__", "", genus_match))
    } else {
      return(taxa_string)
    }
  }
  
  # Prepare labels for top taxa
  res$label <- ""
  sig_res <- res[res$Significance != ns_label, ]
  if (nrow(sig_res) > 0) {
    if (show_all_sig) {
      res$label[res$Significance != ns_label] <- sapply(res$Taxa[res$Significance != ns_label], extract_genus_species)
    } else {
      sig_res <- sig_res[order(abs(sig_res$lfc), decreasing = TRUE), ]
      sig_res <- sig_res[!duplicated(sig_res$Taxa), ]
      top_taxa <- head(sig_res, min(top_n, nrow(sig_res)))
      res$label[match(top_taxa$Taxa, res$Taxa)] <- sapply(top_taxa$Taxa, extract_genus_species)
    }
  }
  
  # Modern color scheme with better contrast
  shape_values <- c(24, 21, 25)
  fill_values <- c("#E64B35", "#CCCCCC", "#4DBBD5")
  color_values <- c("#B03A2E", "#666666", "#2874A6")
  names(shape_values) <- names(fill_values) <- names(color_values) <- 
    c(up_label, ns_label, down_label)
  
  # Create enhanced ggplot with compact theme for A5
  p <- ggplot(res, aes(x = lfc, y = negLogP)) +
    theme_bw(base_size = 9) +
    theme(
      panel.grid.major = element_line(color = "grey90", linewidth = 0.2),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", linewidth = 0.8),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 10),
      plot.subtitle = element_text(hjust = 0.5, color = "grey40", size = 7),
      axis.title = element_text(face = "bold", size = 9),
      axis.text = element_text(color = "black", size = 7),
      legend.position = "bottom",
      legend.title = element_text(face = "bold", size = 8),
      legend.text = element_text(size = 7),
      legend.key.size = unit(0.7, "lines"),
      legend.background = element_rect(fill = "white", color = "grey80"),
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white"),
      plot.margin = margin(5, 5, 5, 5)
    ) +
    geom_vline(xintercept = c(-lfc_thresh, lfc_thresh), 
               linetype = "dashed", color = "grey30", linewidth = 0.4, alpha = 0.7) +
    geom_hline(yintercept = -log10(padj_thresh), 
               linetype = "dashed", color = "grey30", linewidth = 0.4, alpha = 0.7) +
    geom_point(aes(shape = Significance, fill = Significance),
               size = point_size, alpha = alpha, color = "black", stroke = 0.2) +
    scale_shape_manual(values = shape_values) +
    scale_fill_manual(values = fill_values) +
    scale_color_manual(values = color_values) +
    geom_text_repel(
      data = subset(res, label != ""),
      aes(label = label, color = Significance),
      size = font_size,
      max.overlaps = 20,
      box.padding = 0.3,
      point.padding = 0.2,
      segment.color = "grey50",
      segment.size = 0.2,
      segment.alpha = 0.5,
      min.segment.length = 0,
      force = 1.5,
      show.legend = FALSE,
      fontface = "italic"
    ) +
    labs(
      x = expression(bold(Log[2]~FC)),
      y = expression(bold(-Log[10]~FDR)),
      title = paste(base, "vs", other),
      subtitle = paste(base, "=", up_count, "|", other, "=", down_count),
      fill = "Significance",
      shape = "Significance"
    ) +
    guides(
      fill = guide_legend(override.aes = list(size = 3, alpha = 1), nrow = 1),
      shape = guide_legend(override.aes = list(size = 3, alpha = 1), nrow = 1)
    )
  
  return(p)
}

# 5. Generate all three volcano plots
plot_list <- list()
for (comp in names(t_results)) {
  comparison <- strsplit(comp, "_vs_")[[1]]
  base <- comparison[1]
  other <- comparison[2]
  plot_list[[comp]] <- plot_volcano_label(t_results[[comp]], base, other, 
                                          padj_thresh = 0.05, lfc_thresh = 0.3, 
                                          top_n = 10)
}

# 6. Combine plots into one row on A5 paper
# A5 dimensions: 148mm x 210mm (5.83 x 8.27 inches) in landscape becomes 210mm x 148mm
combined_plot <- grid.arrange(
  grobs = plot_list,
  ncol = 3,
  nrow = 1
)

# 7. Save combined plot to A5 landscape
ggsave("volcano_combined_A5_landscape.png", 
       plot = combined_plot, 
       width = 210, height = 148, units = "mm", 
       dpi = 600, bg = "white")

ggsave("volcano_combined_A5_landscape.pdf", 
       plot = combined_plot, 
       width = 210, height = 148, units = "mm", 
       device = cairo_pdf)

print("Combined volcano plots saved as A5 landscape (210mm x 148mm)")
# Risk A5合并到一张图中####
# 1. Load necessary libraries
library(microeco)
library(ggplot2)
library(ggrepel)
library(gridExtra)
library(grid)

# 2. Prepare the dataset for analysis
mt_sub <- mt$clone()

# Define the three pairwise comparisons
comparisons <- list(
  c("1.Low.risk", "2.Moderate.risk"), 
  c("2.Moderate.risk", "3.High.risk"), 
  c("1.Low.risk", "3.High.risk")
)

# Initialize a list to store the ANCOM-BC2 results
t_results <- list()

# 3. Perform pairwise differential abundance analysis using a loop
for (comp in comparisons) {
  mt_temp <- mt_sub$clone()
  mt_temp$sample_table <- mt_temp$sample_table[mt_temp$sample_table$Risk1 %in% comp, ]
  mt_temp$otu_table <- mt_temp$otu_table[, rownames(mt_temp$sample_table)]
  
  t_result <- trans_diff$new(
    dataset = mt_temp,
    method = "ancombc2",
    group = "Risk1",
    taxa_level = "Species",
    filter_thres = 0.0000001
  )
  
  t_results[[paste(comp[1], comp[2], sep = "_vs_")]] <- t_result
}

# 4. Enhanced custom function to generate volcano plots (without saving individually)
plot_volcano_label <- function(trans_diff_obj, base, other, 
                               padj_thresh = 0.05, lfc_thresh = 0.3,
                               top_n = 10, show_all_sig = FALSE,
                               point_size = 1.8, alpha = 0.7, font_size = 2.5) {
  
  if (is.null(trans_diff_obj$res_diff)) {
    stop("trans_diff_obj must contain a res_diff data frame.")
  }
  
  res <- trans_diff_obj$res_diff
  res <- subset(res, !is.na(P.adj) & !is.na(lfc) & Factors != "(Intercept)")
  if (nrow(res) == 0) {
    warning("No valid data points after filtering.")
    return(ggplot() + geom_text(aes(x = 0, y = 0, label = "No data")) + theme_void())
  }
  
  res$negLogP <- -log10(res$P.adj + 1e-10)
  
  # Define more descriptive labels
  up_label <- paste("Enriched in", base)
  down_label <- paste("Enriched in", other)
  ns_label <- "Not significant"
  
  res$Significance <- ns_label
  res$Significance[res$P.adj < padj_thresh & res$lfc > lfc_thresh] <- down_label  # sign fix 20261230: CSAI lfc > 0 = other (right, non-reference) group
  res$Significance[res$P.adj < padj_thresh & res$lfc < -lfc_thresh] <- up_label  # sign fix 20261230: CSAI lfc < 0 = base (left, reference) group
  
  up_count <- sum(res$Significance == up_label, na.rm = TRUE)
  down_count <- sum(res$Significance == down_label, na.rm = TRUE)
  total_count <- nrow(res)
  
  # Function to extract genus and species names
  extract_genus_species <- function(taxa_string) {
    # Extract content between g__ and s__
    genus_match <- regmatches(taxa_string, regexpr("g__[^|;]+", taxa_string))
    species_match <- regmatches(taxa_string, regexpr("s__[^|;]+", taxa_string))
    
    if (length(genus_match) > 0 && length(species_match) > 0) {
      genus <- sub("g__", "", genus_match)
      species <- sub("s__", "", species_match)
      return(paste(genus, species))
    } else if (length(genus_match) > 0) {
      return(sub("g__", "", genus_match))
    } else {
      return(taxa_string)
    }
  }
  
  # Prepare labels for top taxa
  res$label <- ""
  sig_res <- res[res$Significance != ns_label, ]
  if (nrow(sig_res) > 0) {
    if (show_all_sig) {
      res$label[res$Significance != ns_label] <- sapply(res$Taxa[res$Significance != ns_label], extract_genus_species)
    } else {
      sig_res <- sig_res[order(abs(sig_res$lfc), decreasing = TRUE), ]
      sig_res <- sig_res[!duplicated(sig_res$Taxa), ]
      top_taxa <- head(sig_res, min(top_n, nrow(sig_res)))
      res$label[match(top_taxa$Taxa, res$Taxa)] <- sapply(top_taxa$Taxa, extract_genus_species)
    }
  }
  
  # Modern color scheme with better contrast
  shape_values <- c(24, 21, 25)
  fill_values <- c("#E64B35", "#CCCCCC", "#4DBBD5")
  color_values <- c("#B03A2E", "#666666", "#2874A6")
  names(shape_values) <- names(fill_values) <- names(color_values) <- 
    c(up_label, ns_label, down_label)
  
  # Create enhanced ggplot with compact theme for A5
  p <- ggplot(res, aes(x = lfc, y = negLogP)) +
    theme_bw(base_size = 9) +
    theme(
      panel.grid.major = element_line(color = "grey90", linewidth = 0.2),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", linewidth = 0.8),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 10),
      plot.subtitle = element_text(hjust = 0.5, color = "grey40", size = 7),
      axis.title = element_text(face = "bold", size = 9),
      axis.text = element_text(color = "black", size = 7),
      legend.position = "bottom",
      legend.title = element_text(face = "bold", size = 8),
      legend.text = element_text(size = 7),
      legend.key.size = unit(0.7, "lines"),
      legend.background = element_rect(fill = "white", color = "grey80"),
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white"),
      plot.margin = margin(5, 5, 5, 5)
    ) +
    geom_vline(xintercept = c(-lfc_thresh, lfc_thresh), 
               linetype = "dashed", color = "grey30", linewidth = 0.4, alpha = 0.7) +
    geom_hline(yintercept = -log10(padj_thresh), 
               linetype = "dashed", color = "grey30", linewidth = 0.4, alpha = 0.7) +
    geom_point(aes(shape = Significance, fill = Significance),
               size = point_size, alpha = alpha, color = "black", stroke = 0.2) +
    scale_shape_manual(values = shape_values) +
    scale_fill_manual(values = fill_values) +
    scale_color_manual(values = color_values) +
    geom_text_repel(
      data = subset(res, label != ""),
      aes(label = label, color = Significance),
      size = font_size,
      max.overlaps = 20,
      box.padding = 0.3,
      point.padding = 0.2,
      segment.color = "grey50",
      segment.size = 0.2,
      segment.alpha = 0.5,
      min.segment.length = 0,
      force = 1.5,
      show.legend = FALSE,
      fontface = "italic"
    ) +
    labs(
      x = expression(bold(Log[2]~FC)),
      y = expression(bold(-Log[10]~FDR)),
      title = paste(base, "vs", other),
      subtitle = paste(base, "=", up_count, "|", other, "=", down_count),
      fill = "Significance",
      shape = "Significance"
    ) +
    guides(
      fill = guide_legend(override.aes = list(size = 3, alpha = 1), nrow = 1),
      shape = guide_legend(override.aes = list(size = 3, alpha = 1), nrow = 1)
    )
  
  return(p)
}

# 5. Generate all three volcano plots
plot_list <- list()
for (comp in names(t_results)) {
  comparison <- strsplit(comp, "_vs_")[[1]]
  base <- comparison[1]
  other <- comparison[2]
  plot_list[[comp]] <- plot_volcano_label(t_results[[comp]], base, other, 
                                          padj_thresh = 0.05, lfc_thresh = 0.3, 
                                          top_n = 10)
}

# 6. Combine plots into one row on A5 paper
# A5 dimensions: 148mm x 210mm (5.83 x 8.27 inches) in landscape becomes 210mm x 148mm
combined_plot <- grid.arrange(
  grobs = plot_list,
  ncol = 3,
  nrow = 1
)

# 7. Save combined plot to A5 landscape
ggsave("volcano_combined_A5_landscape.png", 
       plot = combined_plot, 
       width = 210, height = 148, units = "mm", 
       dpi = 600, bg = "white")

ggsave("volcano_combined_A5_landscape.pdf", 
       plot = combined_plot, 
       width = 210, height = 148, units = "mm", 
       device = cairo_pdf)

print("Combined volcano plots saved as A5 landscape (210mm x 148mm)")
#统一配色####
#Plant中Grass 绿色 Shrub 橘色 Tree 紫色；Risk 中 Low 绿色 Moderate 橘色 High 紫色
# 完整代码：生成2张A5火山图并合并为A4竖版 (4行1列)
# 统一使用上三角形状 (24，21，24)，统一配色方案
# Combined Plant & Risk Volcano Plots - A4 Portrait (4 rows x 1 column)
# Unified color scheme: Green, Orange, Purple
# Unified shape: Triangle (24, 21, 24)

library(microeco)
library(ggplot2)
library(ggrepel)
library(gridExtra)
library(grid)

# ============================================================================
# SECTION 1: PLANT ANALYSIS (Tree, Shrub, Grass)
# ============================================================================

mt_sub_plant <- mt$clone()

comparisons_plant <- list(
  c("Tree", "Shrub"),
  c("Tree", "Grass"),
  c("Shrub", "Grass")
)

t_results_plant <- list()

for (comp in comparisons_plant) {
  mt_temp <- mt_sub_plant$clone()
  mt_temp$sample_table <- mt_temp$sample_table[mt_temp$sample_table$Plant %in% comp, ]
  mt_temp$otu_table <- mt_temp$otu_table[, rownames(mt_temp$sample_table)]
  
  t_result <- trans_diff$new(
    dataset = mt_temp,
    method = "ancombc2",
    group = "Plant",
    taxa_level = "Species",
    filter_thres = 0.0000001
  )
  
  t_results_plant[[paste(comp[1], comp[2], sep = "_vs_")]] <- t_result
}

# ============================================================================
# SECTION 2: RISK ANALYSIS (Low, Moderate, High)
# ============================================================================

mt_sub_risk <- mt$clone()

comparisons_risk <- list(
  c("1.Low.risk", "2.Moderate.risk"), 
  c("2.Moderate.risk", "3.High.risk"), 
  c("1.Low.risk", "3.High.risk")
)

t_results_risk <- list()

for (comp in comparisons_risk) {
  mt_temp <- mt_sub_risk$clone()
  mt_temp$sample_table <- mt_temp$sample_table[mt_temp$sample_table$Risk1 %in% comp, ]
  mt_temp$otu_table <- mt_temp$otu_table[, rownames(mt_temp$sample_table)]
  
  t_result <- trans_diff$new(
    dataset = mt_temp,
    method = "ancombc2",
    group = "Risk1",
    taxa_level = "Species",
    filter_thres = 0.0000001
  )
  
  t_results_risk[[paste(comp[1], comp[2], sep = "_vs_")]] <- t_result
}

# ============================================================================
# SECTION 3: UNIFIED PLOTTING FUNCTION
# ============================================================================

plot_volcano_unified <- function(trans_diff_obj, base, other, 
                                 color_map,
                                 padj_thresh = 0.05, lfc_thresh = 0.3,
                                 top_n = 10, show_all_sig = FALSE,
                                 point_size = 1.8, alpha = 0.7, font_size = 2.5) {
  
  if (is.null(trans_diff_obj$res_diff)) {
    stop("trans_diff_obj must contain a res_diff data frame.")
  }
  
  res <- trans_diff_obj$res_diff
  res <- subset(res, !is.na(P.adj) & !is.na(lfc) & Factors != "(Intercept)")
  if (nrow(res) == 0) {
    warning("No valid data points after filtering.")
    return(ggplot() + geom_text(aes(x = 0, y = 0, label = "No data")) + theme_void())
  }
  
  res$negLogP <- -log10(res$P.adj + 1e-10)
  
  up_label <- paste("Enriched in", base)
  down_label <- paste("Enriched in", other)
  ns_label <- "Not significant"
  
  res$Significance <- ns_label
  # sign fix 20261230: reference level is the alphabetically first group name.
  # Plant titles put the alphabetically later name on the left (base > other): lfc > 0 = base, unchanged.
  # CSAI titles put the alphabetically earlier name on the left (base < other): lfc > 0 = other.
  pos_label <- if (base < other) down_label else up_label
  neg_label <- if (base < other) up_label else down_label
  res$Significance[res$P.adj < padj_thresh & res$lfc > lfc_thresh] <- pos_label
  res$Significance[res$P.adj < padj_thresh & res$lfc < -lfc_thresh] <- neg_label
  
  up_count <- sum(res$Significance == up_label, na.rm = TRUE)
  down_count <- sum(res$Significance == down_label, na.rm = TRUE)
  
  extract_genus_species <- function(taxa_string) {
    genus_match <- regmatches(taxa_string, regexpr("g__[^|;]+", taxa_string))
    species_match <- regmatches(taxa_string, regexpr("s__[^|;]+", taxa_string))
    
    if (length(genus_match) > 0 && length(species_match) > 0) {
      genus <- sub("g__", "", genus_match)
      species <- sub("s__", "", species_match)
      return(paste(genus, species))
    } else if (length(genus_match) > 0) {
      return(sub("g__", "", genus_match))
    } else {
      return(taxa_string)
    }
  }
  
  res$label <- ""
  sig_res <- res[res$Significance != ns_label, ]
  if (nrow(sig_res) > 0) {
    if (show_all_sig) {
      res$label[res$Significance != ns_label] <- sapply(res$Taxa[res$Significance != ns_label], extract_genus_species)
    } else {
      sig_res <- sig_res[order(abs(sig_res$lfc), decreasing = TRUE), ]
      sig_res <- sig_res[!duplicated(sig_res$Taxa), ]
      top_taxa <- head(sig_res, min(top_n, nrow(sig_res)))
      res$label[match(top_taxa$Taxa, res$Taxa)] <- sapply(top_taxa$Taxa, extract_genus_species)
    }
  }
  
  # Unified shapes: triangle (24), circle (21), triangle (24)
  shape_values <- c(24, 21, 24)
  
  # Get colors from color_map
  fill_base <- color_map[[base]]
  fill_other <- color_map[[other]]
  fill_values <- c(fill_base, "#CCCCCC", fill_other)
  
  # Darker borders for better contrast
  color_values <- c(
    colorspace::darken(fill_base, 0.3),
    "#666666",
    colorspace::darken(fill_other, 0.3)
  )
  
  names(shape_values) <- names(fill_values) <- names(color_values) <- 
    c(up_label, ns_label, down_label)
  
  p <- ggplot(res, aes(x = lfc, y = negLogP)) +
    theme_bw(base_size = 9) +
    theme(
      panel.grid.major = element_line(color = "grey90", linewidth = 0.2),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", linewidth = 0.8),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 10),
      plot.subtitle = element_text(hjust = 0.5, color = "grey40", size = 7),
      axis.title = element_text(face = "bold", size = 9),
      axis.text = element_text(color = "black", size = 7),
      legend.position = "bottom",
      legend.title = element_text(face = "bold", size = 8),
      legend.text = element_text(size = 7),
      legend.key.size = unit(0.7, "lines"),
      legend.background = element_rect(fill = "white", color = "grey80"),
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white"),
      plot.margin = margin(5, 5, 5, 5)
    ) +
    geom_vline(xintercept = c(-lfc_thresh, lfc_thresh), 
               linetype = "dashed", color = "grey30", linewidth = 0.4, alpha = 0.7) +
    geom_hline(yintercept = -log10(padj_thresh), 
               linetype = "dashed", color = "grey30", linewidth = 0.4, alpha = 0.7) +
    geom_point(aes(shape = Significance, fill = Significance),
               size = point_size, alpha = alpha, color = "black", stroke = 0.2) +
    scale_shape_manual(values = shape_values) +
    scale_fill_manual(values = fill_values) +
    scale_color_manual(values = color_values) +
    geom_text_repel(
      data = subset(res, label != ""),
      aes(label = label, color = Significance),
      size = font_size,
      max.overlaps = 20,
      box.padding = 0.3,
      point.padding = 0.2,
      segment.color = "grey50",
      segment.size = 0.2,
      segment.alpha = 0.5,
      min.segment.length = 0,
      force = 1.5,
      show.legend = FALSE,
      fontface = "italic"
    ) +
    labs(
      x = expression(bold(Log[2]~FC)),
      y = expression(bold(-Log[10]~FDR)),
      title = paste(base, "vs", other),
      subtitle = paste(base, "=", up_count, "|", other, "=", down_count),
      fill = "Significance",
      shape = "Significance"
    ) +
    guides(
      fill = guide_legend(override.aes = list(size = 3, alpha = 1), nrow = 1),
      shape = guide_legend(override.aes = list(size = 3, alpha = 1), nrow = 1)
    )
  
  return(p)
}

# ============================================================================
# SECTION 4: DEFINE COLOR SCHEMES
# ============================================================================

# Plant colors: Grass=Green, Shrub=Orange, Tree=Purple
color_map_plant <- list(
  "Grass" = "#4CAF50",    # Green
  "Shrub" = "#FF9800",    # Orange
  "Tree" = "#9C27B0"      # Purple
)

# Risk colors: Low=Green, Moderate=Orange, High=Purple
color_map_risk <- list(
  "1.Low.risk" = "#4CAF50",       # Green
  "2.Moderate.risk" = "#FF9800",  # Orange
  "3.High.risk" = "#9C27B0"       # Purple
)

# ============================================================================
# SECTION 5: GENERATE ALL PLOTS
# ============================================================================

# Generate Plant plots
plot_list_plant <- list()
for (comp in names(t_results_plant)) {
  comparison <- strsplit(comp, "_vs_")[[1]]
  base <- comparison[1]
  other <- comparison[2]
  plot_list_plant[[comp]] <- plot_volcano_unified(
    t_results_plant[[comp]], base, other,
    color_map = color_map_plant,
    padj_thresh = 0.05, lfc_thresh = 0.3, top_n = 10
  )
}

# Generate Risk plots
plot_list_risk <- list()
for (comp in names(t_results_risk)) {
  comparison <- strsplit(comp, "_vs_")[[1]]
  base <- comparison[1]
  other <- comparison[2]
  plot_list_risk[[comp]] <- plot_volcano_unified(
    t_results_risk[[comp]], base, other,
    color_map = color_map_risk,
    padj_thresh = 0.05, lfc_thresh = 0.3, top_n = 10
  )
}

# Combine Plant plots (row 1)
combined_plant <- arrangeGrob(
  grobs = plot_list_plant,
  ncol = 3, nrow = 1,
  top = textGrob("Plant Type Comparisons", 
                 gp = gpar(fontsize = 14, fontface = "bold"))
)

# Combine Risk plots (row 2)
combined_risk <- arrangeGrob(
  grobs = plot_list_risk,
  ncol = 3, nrow = 1,
  top = textGrob("Risk Level Comparisons", 
                 gp = gpar(fontsize = 14, fontface = "bold"))
)

# ============================================================================
# SECTION 6: COMBINE INTO A4 PORTRAIT (210mm x 297mm)
# ============================================================================

final_plot <- arrangeGrob(
  combined_plant,
  combined_risk,
  ncol = 1, nrow = 2,
  heights = c(1, 1)
)

# Save as PNG
ggsave("volcano_combined_A4_portrait.png", 
       plot = final_plot, 
       width = 210, height = 297, units = "mm", 
       dpi = 600, bg = "white")

# Save as PDF
ggsave("volcano_combined_A4_portrait.pdf", 
       plot = final_plot, 
       width = 210, height = 297, units = "mm", 
       device = cairo_pdf)

print("Combined volcano plots saved as A4 portrait (210mm x 297mm)")
print("Color scheme: Green, Orange, Purple")
print("Shape scheme: Triangle (24), Circle (21), Triangle (24)")


#尝试能否用三元图来构建####


###############------Personality experiment------##########
#2.ternary plot 补充绘图####
t1 <- trans_abund$new(dataset = Bacteria, taxrank = "Phylum", ntaxa = 10, groupmean = "Plant")
g7 <-t1$plot_tern()
g7
ggsave("2.0 ternary_Bacteria_Phylum10.png", g7, width = 10, height = 8)
ggsave("2.0 ternary_Bacteria_Phylum10.pdf", g7, width = 10, height = 8)


#4.Asgard group####
#只把柱状图中Asgardarchaeota改为红色，其他颜色保持不变
Asgard<-clone(mt)
Asgard$tax_table <- subset(Asgard $tax_table, Phylum == "p__Asgardarchaeota")
Asgard$tidy_dataset()
Asgard 
print(Asgard$tax_table)
#4.Abundance####
#all Abundance Asgard
t2 <- trans_abund$new(dataset = mt, taxrank = "Phylum", ntaxa = 30, groupmean = "Plant")
g1 <- t2$plot_bar(others_color = "grey70", xtext_keep = T, legend_text_italic = FALSE) +
  theme_bw() +  
  theme(panel.grid.major = element_blank(),  
        panel.grid.minor = element_blank(),
        axis.text.x = element_text(angle = 30, hjust = 1)) +
  scale_fill_manual(values = c("Asgardarchaeota" = "red"),
                    breaks = "Asgardarchaeota")
g1
# return a ggplot2 object
ggsave("4.0 abundance_Asgard.pdf", g1, width = 16, height = 10)
ggsave("4.0 abundance_Asgard.png", g1, width = 16, height = 10)
#only Asgard
t11 <- trans_abund$new(dataset = Asgard, taxrank = "Class", ntaxa = 30, high_level = "Phylum", delete_taxonomy_prefix = F)
print(t11$data_abund)
g5 <- t11$plot_bar(ggnested = TRUE, facet = c("Plant", "Plant"), 
                   clustering = F,xtext_angle = 45, coord_flip = F)+
  scale_fill_manual(values = c("red", "blue", "green", "orange", "purple"))
g5
test1 <- trans_abund$new(dataset = Asgard, taxrank = "Class", ntaxa = 20, show = 0, high_level = "Phylum", high_level_fix_nsub = 3, delete_taxonomy_prefix = FALSE)
g5<-test1$plot_bar(ggnested = TRUE, high_level_add_other = TRUE, xtext_angle = 30, facet = c("Plant", "Plant"))
g5
ggsave("4.1 abundance_Asgard_nested.pdf", g5, width = 16, height = 10)
ggsave("4.1 abundance_Asgard_nested.png", g5, width = 16, height = 10)
#4.Class level####
# fixed subclass number in each phylum
test1 <- trans_abund$new(dataset = Asgard, taxrank = "Class", ntaxa = 30, show = 0, high_level = "Phylum", high_level_fix_nsub = 4)
test1$plot_bar(ggnested = TRUE, xtext_angle = 30, facet = c("Plant", "Plant"))
test1$plot_bar(ggnested = TRUE, xtext_angle = 0, facet = c("Plant", "Plant"), coord_flip = TRUE)
t1 <- trans_abund$new(dataset = mt, taxrank = "Phylum", ntaxa = 30, groupmean = "Plant")
# require package ggh4x, first run install.packages("ggh4x") if not installed
g1 <- t1$plot_bar(others_color = "grey70", facet ="Type", xtext_keep = FALSE, legend_text_italic = FALSE, barwidth = 1)+ 
  theme_classic() + 
  theme(axis.title.y = element_text(size = 18),
        axis.text.x = element_text(angle = 30, hjust = 1, size = 5))
g1
ggsave("4.0 abundance_Phylum_Type.pdf", g1, width = 16, height = 10)
ggsave("4.0 abundance_Phylum_Type.png", g1, width = 16, height = 10) 
#Type3####
Type3<-clone(mt)
Type3$sample_table <- subset(Type3$sample_table, Type == "S2")
Type3$tidy_dataset()
Type3 
print(Type3$tax_table)
t7 <- trans_abund$new(dataset = Type3 , taxrank = "Phylum", ntaxa = 30,groupmean = "Plant")
g7 <- t7$plot_bar(bar_full = FALSE, clustering = FALSE, 
                  others_color = "grey70", legend_text_italic = FALSE)+ 
  theme_classic() + 
  theme(axis.title.y = element_text(size = 18),
        axis.text.x = element_text(angle = 30, hjust = 1, size = 5))
g7
ggsave("1.1 Phylum30_plot_S2.png", g7, width = 10, height = 6)
ggsave("1.1 Phylum30_plot_S2.pdf", g7, width = 10, height = 6)
#network####
library(microeco)
#network
t17 <- trans_network$new(dataset = mt, cor_method = "spearman", filter_thres = 0.001)
# return t1$res_cor_p list, containing two tables: correlation coefficient table and p value table
if(!require("WGCNA")) install.packages("WGCNA", repos = BiocManager::repositories())
t17<- trans_network$new(dataset = mt, cor_method = "spearman", 
                        use_WGCNA_pearson_spearman = TRUE, filter_thres = 0.0001)

t17$cal_network(COR_p_thres = 0.01, COR_optimization = TRUE)
# use arbitrary coefficient threshold to contruct network
t17$cal_network(COR_p_thres = 0.05, COR_cut = 0.4)
t17$cal_module(method = "cluster_fast_greedy")
t17$save_network(filepath = "network.gexf")
t17$cal_network_attr()
t17$res_network_attr
# return t1$res_network
library(ggraph)
p1<-t17$plot_network(method = "ggraph", node_color = "Phylum")
p1
ggsave("15 network.pdf", p1, width = 16, height= 10)
ggsave("15 network.png", p1, width = 16, height= 10)

# use networkD3 package method for the dynamic network visualization in R
# If networkD3 is not installed; first install it with command: install.packages("networkD3")
t17$plot_network(method = "networkD3", node_color = "module")
t17$plot_network(method = "networkD3", node_color = "Phylum")

# return t1$res_network
t17$get_node_table(node_roles = TRUE)
t17$get_edge_table()
# return t1$res_edge_table 
t17$get_adjacency_matrix()
# add_label = TRUE can be used to directly add text label for points
p2<-t17$plot_taxa_roles(use_type = 1)
p2
ggsave("16 network_module connectivity.pdf", p2, width = 16, height= 10)
ggsave("16 network_module connectivity.png", p2, width = 16, height= 10)
#plot node roles with phylum information
p2<-t17$plot_taxa_roles(use_type = 2)
p2
ggsave("17 network_node_phylum.pdf", p2, width = 16, height= 10)
ggsave("17 network_node_phylum.png", p2, width = 16, height= 10)
#the first principal component of PCA, represents the main variance of the abundance in the species of the module.
# use_col is used to select a column of t1$res_node_table
#sum link
t17$cal_sum_links(taxa_level = "Phylum")
# interactive visualization; require chorddiag package; see https://github.com/mattflor/chorddiag
p4<-t17$plot_sum_links(plot_pos = TRUE, plot_num = 15, color_values = RColorBrewer::brewer.pal(15, "Paired"))
p4
# From v1.2.0, method = "circlize" is available for conveniently saving the static plot
# If circlize package is not installed, first run: install.packages("circlize")
# ?????????????????????,??????PDF??????
pdf("18 network_cicle.pdf", width = 16, height = 10)
# ????????????
p4 <- t17$plot_sum_links(method = "circlize", transparency = 0.2, annotationTrackHeight = circlize::mm_h(c(5, 5)))
# ??????PDF??????,?????????????????????????????????
dev.off()
# ???????????????,???????????????PNG??????
png("18 network_circle.png", width = 16 * 300, height = 10 * 300, res = 300) # ???????????????
# ??????????????????
p4 <- t17$plot_sum_links(method = "circlize", transparency = 0.2, annotationTrackHeight = circlize::mm_h(c(5, 5)))
# ??????PNG??????
dev.off()

#ANCOMBC尝试安装，移除，更新r，卸载老版本，重新打开r，加载rstudio####
#查看版本
R.version.string
#保存当前安装的包
installed_packages <- installed.packages()[,"Package"]
save(installed_packages, file = "installed_packages.RData")
#恢复已安装的包
load("installed_packages.RData")
install.packages(setdiff(installed_packages, installed.packages()[,"Package"]))
remove.packages("ANCOMBC")
#ANCOMBC####
#installation
if (!require("BiocManager", quietly = TRUE))    
  install.packages("BiocManager")
options(repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))
#install.packages(c("gmp", "Rmpfr"))
#install.packages(c("ECOSolveR", "scs", "osqp", "CVXR"))
#install.packages(c("energy", "doRNG", "Matrix", "phyloseq"))
#BiocManager::install("ANCOMBC")
#手动安装
#install.packages("D:/paper/PHD/20250114szuplantmicrobia/3.project/ANCOMBC_2.10.1.zip", repos = NULL, type = "source")
# 安装 BiocManager（如果还没安装）
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
# 安装 ANCOMBC 及其依赖
packages <- c("ANCOMBC", "doRNG", "energy", "gtools", "Matrix", "phyloseq", "Rcpp", "ggplot2")
for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, dependencies = TRUE)
  }
}
# 安装 BiocManager（如果还没安装）
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
# 安装 ANCOMBC 及其依赖，包括 phyloseq
BiocManager::install(c("phyloseq", "ANCOMBC"), ask = FALSE)
# 安装其他常见依赖（防止缺包）
install.packages(c("doRNG", "energy", "gtools", "Matrix", "lmerTest", "multcomp", "Rcpp", "ggplot2"))
# 安装成功
# 加载 ANCOMBC
library(ANCOMBC)
# 检查加载情况
sessionInfo()
#ANCOM-BC2 also supports testing for continuous covariates and multi-group comparisons, 
#including the global test, pairwise directional test, Dunnett's type of test, and trend test.
#检查结构0 neg_lb = TRUE
#sample size per group is relatively large (e.g. > 30).
#for example
#安装microbiome
# First install devtools if not installed
install.packages("devtools")
library(devtools)
# Then install microbiome from GitHub
devtools::install_github("microbiome/microbiome")
library(microbiome)
#或者
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("microbiome")
library(microbiome)


library(ANCOMBC)
if (requireNamespace("microbiome", quietly = TRUE)) {
  data(dietswap, package = "microbiome")
  # run ancombc2 function
  set.seed(123)
  # Note that setting max_iter = 1 and B = 1 is only for the sake of speed
  # Use default or larger values for max_iter and B for better performance
  out = ancombc2(data = dietswap, tax_level = "Family",
                 fix_formula = "nationality + timepoint + bmi_group",
                 rand_formula = NULL,
                 p_adj_method = "holm", pseudo_sens = TRUE,
                 prv_cut = 0.10, lib_cut = 1000, s0_perc = 0.05,
                 group = "bmi_group", struc_zero = TRUE, neg_lb = TRUE,
                 alpha = 0.05, n_cl = 1, verbose = TRUE,
                 global = TRUE, pairwise = TRUE, dunnet = TRUE, trend = TRUE,
                 iter_control = list(tol = 1e-2, max_iter = 1, verbose = TRUE),
                 em_control = list(tol = 1e-5, max_iter = 1),
                 lme_control = lme4::lmerControl(),
                 mdfdr_control = list(fwer_ctrl_method = "holm", B = 1),
                 trend_control = list(contrast =
                                        list(matrix(c(1, 0, -1, 1),
                                                    nrow = 2,
                                                    byrow = TRUE)),
                                      node = list(2),
                                      solver = "ECOS",
                                      B = 1))
  res_prim = out$res
  res_global = out$res_global
  res_pair = out$res_pair
  res_dunn = out$res_dunn
  res_trend = out$res_trend
} else {
  message("The 'microbiome' package is not installed. Please install it to use this example.")
}

?ancombc2
?ancombc 
?ancom
?secom_linear
?secom_dist

#rare data####
# first clone the data
mt_rarefied <- clone(mt)
# use sample_sums to check the sequence numbers in each sample
mt_rarefied$sample_sums() %>% range
# As an example, use 10000 sequences in each sample
mt_rarefied$rarefy_samples(sample.size = 10000)
mt_rarefied$sample_sums() %>% range
# If you want to add Faith's phylogenetic diversity, use PD = TRUE, this will be a little slow
mt_rarefied$cal_alphadiv(PD = FALSE)
# return alpha_diversity in the object
class(mt_rarefied$alpha_diversity)
# save alpha_diversity to a directory
mt_rarefied$save_alphadiv(dirpath = "alpha_diversity")
# unifrac = FALSE means do not calculate unifrac metric
# require GUniFrac package installed
mt_rarefied$cal_betadiv(unifrac = FALSE)
# return beta_diversity list in the object
class(mt_rarefied$beta_diversity)
# save beta_diversity to a directory
mt_rarefied$save_betadiv(dirpath = "beta_diversity")
t1 <- trans_abund$new(dataset = mt_rarefied, taxrank = "Phylum", ntaxa = 10, groupmean = "Plant")
g7 <- t1$plot_bar(others_color = "grey70", legend_text_italic = FALSE)
g7 + theme_classic() + theme(axis.title.y = element_text(size = 18))

#unclassified genus level####
library(microeco)
library(magrittr)
mt
# replace g__ with g__unclassified
mt$tax_table$Genus[grepl("__$", mt$tax_table$Genus)] %<>% paste0(., "unclassified")
# must use cal_abund to recalculate the abundance
mt$cal_abund()
# delete_full_prefix = FALSE is necessary to show full taxonomy
t1 <- trans_abund$new(dataset = mt, taxrank = "Order", ntaxa = 12)
t1$plot_bar()
mt_raw <- clone(mt)
mt$tax_table %<>% base::subset(Domain == "d__Bacteria" | Domain== "d__Archaea" | Domain== "d__Eukaryota"| Domain== "d__Unassigned")
mt
#assignments "mitochondria" or "chloroplast".
mt$filter_pollution(taxa = c("mitochondria", "chloroplast"))
mt
#OTU and sample information consistent
mt$tidy_dataset()
mt
#check the sequence numbers in each sample
mt$sample_sums() %>% range
## As an example, use 10000 sequences in each sample
#mt$rarefy_samples(sample.size = 1000)
mt
#save all the basic data in microtable object to local files, including feature abundance, metadata, taxonomic table, phylogenetic tree and representative sequences.
mt$save_table(dirpath = "basic_files", sep = ",")

#ALDEx2_kw = ANCOMBC2####
# 'ALDEx2_t' and 'ALDEx2_kw' methods; use ?trans_diff to see detailed description of the methods
# If ALDEx2 package is not installed, please first run: BiocManager::install("ALDEx2")
# ALDEx2_kw
#ALDEx2_kwPhylum####
t1 <- trans_diff$new(dataset = mt, method = "ALDEx2_kw", group = "Plant", taxa_level = "Phylum", filter_thres = 0.0000001)
t1$plot_diff_abund(use_number = 1:30, group_order = c("Tree","Shrub","Grass"))
t1$plot_diff_bar(use_number = 1:20)
t1$plot_diff_abund(use_number = 1:30, group_order = c("Tree","Shrub","Grass"), add_sig = TRUE)
#ALDEx2_kwGenus####
t1 <- trans_diff$new(dataset = mt, method = "ALDEx2_kw", group = "Plant", taxa_level = "Genus", filter_thres = 0.0000001)
t1$plot_diff_abund(use_number = 1:30, group_order = c("Tree","Shrub","Grass"))
t1$plot_diff_bar(use_number = 1:20)
t1$plot_diff_abund(use_number = 1:30, group_order = c("Tree","Shrub","Grass"), add_sig = TRUE)
##ANCOMBC2 method####
#heatmap
# when fix_formula is not provided (necessary in ancombc2 function of ANCOMBC package), it will be assigned automatically by using group parameter
# Restart R if there is an error that "Error in model.matrix.formula(): data must be a data.frame"
t1 <- trans_diff$new(dataset = mt, method = "ancombc2", group = "Plant", taxa_level = "OTU", filter_thres = 0.01)
t1$plot_diff_bar(keep_full_name = TRUE, heatmap_cell = "P.adj", heatmap_sig = "Significance", heatmap_x = "Factors", heatmap_y = "Taxa")
#heatmap
t1 <- trans_diff$new(dataset = mt, method = "ancombc2", group = "Plant", taxa_level = "Phylum", filter_thres = 0.01)
t1$plot_diff_bar(keep_full_name = TRUE, heatmap_cell = "P.adj", heatmap_sig = "Significance", heatmap_x = "Factors", heatmap_y = "Taxa")
# add a continuous variable
tmp <- clone(mt)
tmp$sample_table <- data.frame(tmp$sample_table, env_data_16S[rownames(tmp$sample_table), ])
t2 <- trans_diff$new(dataset = tmp, method = "ancombc2", group = NULL, fix_formula = "pH+Group", taxa_level = "OTU", filter_thres = 0.005)
# original results t2$res_diff_raw
# converted result t2$res_diff
View(t2$res_diff)
#Abundance####
#2.radar####
t1 <- trans_abund$new(dataset = Bacteria, taxrank = "Phylum", ntaxa = 8, groupmean = "Plant")
g7 <-t1$plot_radar(values.radar = c("0%", "5%","40%"), grid.min = 0, grid.mid = 0.05, grid.max = 0.4)
g7
ggsave("2.0 Phylum_radar_Bacteria.png", g7, width = 10, height = 8)
ggsave("2.0 Phylum_radar_Bacteria.pdf", g7, width = 10, height = 8)

#2.nest####
library(ggnested)
t11<- trans_abund$new(dataset = Bacteria, taxrank = "Class", ntaxa = 15, high_level = "Phylum", delete_taxonomy_prefix = FALSE)
g5 <- t11$plot_bar(ggnested = TRUE, facet = c("Type", "Plant"), xtext_angle = 45, coord_flip = T)
g5
ggsave("2.0 abundance_bacteria_nested.pdf", g5, width = 16, height = 10)
ggsave("2.0 abundance_bacteria_nested.png", g5, width = 16, height = 10)
#2.barplot Plant Genus ####
t7 <- trans_abund$new(dataset = Archaea, taxrank = "Genus", ntaxa = 30,groupmean = "Plant")
g7 <- t7$plot_bar(bar_full = FALSE, clustering = FALSE, 
                  others_color = "grey70", legend_text_italic = FALSE)+ 
  theme_classic() + 
  theme(axis.title.y = element_text(size = 18),
        axis.text.x = element_text(angle = 30, hjust = 1, size = 11))
g7
ggsave("3.0 Genus15_plot_Archaea.png", g7, width = 5, height = 4)
ggsave("3.0 Genus15_plot_Archaea.pdf", g7, width = 5, height = 4)
#fig5a Phylum level
t7 <- trans_abund$new(dataset = Archaea, taxrank = "Phylum", ntaxa = 10,groupmean = "Plant")
g7 <- t7$plot_bar(bar_full = FALSE, clustering = FALSE, 
                  others_color = "grey70", legend_text_italic = FALSE)+ 
  theme_classic() + 
  theme(axis.title.y = element_text(size = 18),
        axis.text.x = element_text(angle = 30, hjust = 1, size = 11))
g7
ggsave("3.0 Phylum_plot_Archaea.png", g7, width = 12, height = 6)
ggsave("3.0 Phylum_plot_Archaea.pdf", g7, width = 12, height = 6)
#diff####
#2.forest####
# add p_adjust_method = "none"
# use Genus level for parameter taxa_level, if you want to use all taxa, change to "all"
# nresam = 1 and boots = 1 represent no bootstrapping and use all samples directly
t1 <- trans_diff$new(dataset = Bacteria, method = "rf", group = "Plant", taxa_level = "Phylum")
# plot the MeanDecreaseGini bar
# group_order is designed to sort the groups
g1 <- t1$plot_diff_bar(use_number = 1:10, group_order = c("Tree","Shrub","Grass"))
# plot the abundance using same taxa in g1
g2 <- t1$plot_diff_abund(group_order = c("Tree","Shrub","Grass"), select_taxa = t1$plot_diff_bar_taxa, plot_type = "barerrorbar", add_sig = FALSE, errorbar_addpoint = FALSE, errorbar_color_black = TRUE)
# now the y axis in g1 and g2 is same, so we can merge them
# remove g1 legend; remove g2 y axis text and ticks
g1 <- g1 + theme(legend.position = "none")
g2 <- g2 + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.border = element_blank())
p <- g1 %>% aplot::insert_right(g2)
p