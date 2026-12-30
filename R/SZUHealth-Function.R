library(tidyverse)
library(magrittr)
library(ggplot2)
library(microeco)#citation("microeco") ?microeco ?microtable
library(pheatmap)
##########################################################
#########-------Green Space Health risk---------##########
##########################################################
# 设置工作路径 
# Health risk路径位置####
setwd("D:/paper/PHD/20250114szuplantmicrobia/1.3Table")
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
tax[1:5, 1:3]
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
mt$taxa_abund$k[1:5, 1:5]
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
t1 <- trans_abund$new(dataset = mt, taxrank = "Domain", ntaxa = 8, groupmean = "Risk1")
# Require ggalluvial package
library(ggalluvial)
# Plot with x-axis (Plant) ordered from smallest to largest
t1 <- trans_abund$new(dataset = mt, taxrank = "Domain", ntaxa = 15, groupmean = "Risk1")
g1 <- t1$plot_bar(others_color = "grey70", legend_text_italic = FALSE, coord_flip = F,clustering = F)+ 
  theme_classic() + 
  theme(axis.title.y = element_text(size = 18),
        axis.text.x = element_text(angle = 30, hjust = 1, size = 11))
g1
ggsave("0.0 abundance_Domain.pdf", g1, width = 16, height = 10)
ggsave("0.0 abundance_Domain.png", g1, width = 16, height = 10) 
#check data 
str(mt)
colnames(mt$sample_table)
head(mt$sample_table)
unique(mt$sample_table$Risk1)
t1 <- trans_abund$new(dataset = mt, taxrank = "Phylum", ntaxa = 15, groupmean = "Risk1")
g1 <- t1$plot_bar(others_color = "grey70", legend_text_italic = FALSE, coord_flip = F,clustering = F)+ 
  theme_classic() + 
  theme(axis.title.y = element_text(size = 18),
        axis.text.x = element_text(angle = 30, hjust = 1, size = 11))
g1
ggsave("0.0 abundance_Phylum_15.pdf", g1, width = 16, height = 10)
ggsave("0.0 abundance_Phylum_15.png", g1, width = 16, height = 10) 
t1 <- trans_abund$new(dataset = mt, taxrank = "Phylum", ntaxa = 15)
# require package ggh4x, first run install.packages("ggh4x") if not installed
g1 <- t1$plot_bar(others_color = "grey70", facet ="Risk1", xtext_keep = FALSE, legend_text_italic = FALSE, barwidth = 1)+ 
  theme_classic() + 
  theme(axis.title.y = element_text(size = 18),
        axis.text.x = element_text(angle = 30, hjust = 1, size = 5))
g1
ggsave("0.0 abundance_Phylum_Type.pdf", g1, width = 16, height = 10)
ggsave("0.0 abundance_Phylum_Type.png", g1, width = 16, height = 10) 
t1 <- trans_abund$new(dataset = mt, taxrank = "Domain", ntaxa = 15)
# require package ggh4x, first run install.packages("ggh4x") if not installed
g1 <- t1$plot_bar(others_color = "grey70", facet = "Risk1", xtext_keep = FALSE, legend_text_italic = FALSE, barwidth = 1)+ 
  theme_classic() + 
  theme(axis.title.y = element_text(size = 18),
        axis.text.x = element_text(angle = 30, hjust = 1, size = 5))
g1
ggsave("0.0f abundance_Domain_Type.pdf", g1, width = 16, height = 10)
ggsave("0.0f abundance_Domain_Type.png", g1, width = 16, height = 10) 
##########################################################
##########################################################
################-------Result2----------##################
##########################################################
########-----Bacteria Green Space Plant type----##########
#2.Bacteria group####
Bacteria <- clone(mt)
Bacteria$tax_table <- subset(Bacteria$tax_table, Domain == "d__Bacteria")
Bacteria$tidy_dataset()
Bacteria
Bacteria$cal_abund()
class(Bacteria$taxa_abund)
Bacteria$save_abund(dirpath = "Bacteria_abund")
Bacteria$cal_alphadiv(PD = FALSE)
# return alpha_diversity in the object
class(Bacteria$alpha_diversity)
# save alpha_diversity to a directory
Bacteria$save_alphadiv(dirpath = "Bacteria_alpha_diversity")
#beta diversity
Bacteria$cal_betadiv(unifrac = F)
# return beta_diversity list in the object
class(Bacteria$beta_diversity)
# save beta_diversity to a directory
Bacteria$save_betadiv(dirpath = "Bacteria_beta_diversity")
#2.Bacteria venn####
tmp <- Bacteria$merge_samples("Risk1")
t13 <- trans_venn$new(tmp, ratio = "seqratio")
g9<-t13$plot_venn()
g9
ggsave("2.venn_groupBacteria.pdf", g9, width = 16, height = 10)
ggsave("2.venn_groupBacteria.png", g9, width = 16, height = 10)
#2.Bacteria a diversity####
t14 <- trans_alpha$new(dataset = Bacteria, group = "Risk1")
t14$cal_diff(method = "anova", formula = "Risk1")
head(t14$res_diff)
t14$cal_diff(method = "wilcox")
t14$cal_diff(method = "anova")
p1<-t14$plot_alpha(measure = "Chao1", shape = "Risk1", add = "jitter", y_start = 0.1, y_increase = 0.1)
p2<-t14$plot_alpha(measure = "ACE", shape = "Risk1", add = "jitter", y_start = 0.1, y_increase = 0.1)
p3<-t14$plot_alpha(measure = "Shannon", shape = "Risk1", add = "jitter", y_start = 0.1, y_increase = 0.1)
p4<-t14$plot_alpha(measure = "Simpson", shape = "Risk1", add = "jitter", y_start = 0.1, y_increase = 0.1)
combined_plot <- ggarrange(p1, p2, p3, p4, 
                           labels = c("A", "B", "C", "D"), # ????????????
                           ncol = 2, nrow = 2) # ??????????????????
combined_plot
ggsave("2.1 a_diversity_groupBacteria.pdf", combined_plot, width = 16, height = 10)
ggsave("2.1 a_diversity_groupBacteria.png", combined_plot, width = 16, height = 10)
#2.Bacteria b diversity-PCoA####
library(microeco)
library(magrittr)
library(ggplot2)
library(aplot)
# Clone dataset and perform PCoA
dataset <- clone(Bacteria)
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
ggsave("2.2 β_diversity_PCoA_Bacteria.pdf", g1, width = 5, height= 4)
ggsave("2.2 β_diversity_PCoA_Bacteria.png", g1, width = 5, height= 4)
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
ggsave("2.3 β_diversity_box_Bacteria.pdf", g2, width = 5, height= 4)
ggsave("2.3 β_diversity_box_Bacteria.png", g2, width = 5, height= 4)
tmp <- clone(Bacteria)
tmp$sample_table %<>% subset(Risk1%in% c("1.Low.risk","2.Moderate.risk","3.High.risk"))
tmp$tidy_dataset()
t1 <- trans_beta$new(dataset = tmp, group = "Risk1")
g10 <- t1$plot_clustering(group = "Risk1", replace_name = c("Risk1")) 
g10
ggsave("2.4 distence_Bacteria.pdf", g10, width = 16, height= 10)
ggsave("2.4 distence_Bacteria.png", g10, width = 16, height= 10)
#2.Bacteria Abundance####
#p Conditons.T
#Fig.4&5 filtered_Bacteria1% 0.01####
# In this example, the relative abundance threshold is 0.001
# occurrence frequency 0.1; 10% samples should have the target features
filtered_data <- clone(mt)
filtered_data$filter_taxa(rel_abund = 0.001, freq = 0.1)
filtered_data$tax_table <- subset(filtered_data$tax_table, Domain == "d__Bacteria")
filtered_data
filtered_data$cal_abund()
## return taxa_abund list in the object
class(filtered_data$taxa_abund)
#save the taxa abundance file
filtered_data$save_abund(dirpath = "filtered_Bacteria_abund")
#Fig.4a Bacteria Phylum level####
# 使用 trans_abund 计算丰度，按Phylum层级、分组求平均
t1 <- trans_abund$new(dataset = filtered_data, taxrank = "Phylum", ntaxa = 10, groupmean = "Risk1")
g7 <- t1$plot_bar(others_color = "grey70", legend_text_italic = FALSE)
g7 + theme_classic() + theme(axis.title.y = element_text(size = 18))
ggsave("2.0 Phylum10_barplot_Bacteria.png", g7, width = 3, height = 4)
ggsave("2.0 Phylum10_barplot_Bacteria.pdf", g7, width = 3, height = 4)
#Fig.4a donut and radar charts####
t1 <- trans_abund$new(dataset = filtered_data, taxrank = "Phylum", ntaxa = 10, groupmean = "Risk1")
t1$plot_donut(label = FALSE)
g7 <-t1$plot_donut(label = TRUE)
g7
ggsave("2.0 Phylum10_donutplot_Bacteria.png", g7, width = 5, height = 4)
ggsave("2.0 Phylum10_donutplot_Bacteria.pdf", g7, width = 5, height = 4)
#Fig.5a Bacteria Order level####
#Fig.5a donut and radar charts####
t1 <- trans_abund$new(dataset = filtered_data, taxrank = "Order", ntaxa = 10, groupmean = "Risk1")
t1$plot_donut(label = FALSE)
g7 <-t1$plot_donut(label = TRUE)
g7
ggsave("2.0 Order10_donutplot_Bacteria.png", g7, width = 5, height = 4)
ggsave("2.0 Order10_donutplot_Bacteria.pdf", g7, width = 5, height = 4)
###############-------Bacteria diff------###############
#Fig.4b Bacteria anova Phylum####
t16<- trans_diff$new(dataset = Bacteria, method = "anova", group = "Risk1", 
                     taxa_level = "Phylum", filter_thres = 0.0000001)
#设置排列顺序
t16$group_order <- c("1.Low.risk","2.Moderate.risk","3.High.risk")
# 保存 anova 分析结果为 CSV 文件
write.csv(t16$res_diff, file = "Bacteria_anova_result_Phylum.csv", row.names = FALSE)
# 保存丰度表为 CSV 文件
write.csv(t16$res_abund, file = "Bacteria_abundance_table_Phylum.csv", row.names = TRUE)
head(t16$res_diff)
head(t16$res_abund)
#Fig.5b Bacteria anova Genus####
t16<- trans_diff$new(dataset = Bacteria, method = "anova", group = "Risk1", 
                     taxa_level = "Genus", filter_thres = 0.001)
#设置排列顺序
t16$group_order <- c("1.Low.risk","2.Moderate.risk","3.High.risk")
# 保存 anova 分析结果为 CSV 文件
write.csv(t16$res_diff, file = "Bacteria_anova_result_Genus.csv", row.names = FALSE)
# 保存丰度表为 CSV 文件
write.csv(t16$res_abund, file = "Bacteria_abundance_table_Genus.csv", row.names = TRUE)
head(t16$res_diff)
head(t16$res_abund)
# 合并文件思路有问题
#2.1 Phylum level
#Fig.5b Bacteria anova Order####
t16<- trans_diff$new(dataset = Bacteria, method = "anova", group = "Risk1", 
                     taxa_level = "Order", filter_thres = 0.005)
#设置排列顺序
t16$group_order <- c("1.Low.risk","2.Moderate.risk","3.High.risk")
# 保存 anova 分析结果为 CSV 文件
write.csv(t16$res_diff, file = "Bacteria_anova_result_Order.csv", row.names = FALSE)
# 保存丰度表为 CSV 文件
write.csv(t16$res_abund, file = "Bacteria_abundance_table_Order.csv", row.names = TRUE)
head(t16$res_diff)
head(t16$res_abund)
# 合并文件思路有问题
#2.1 Phylum level
#Fig.4b Claude 4 ANOVA Phylum level 分析####
# 读取两个CSV文件
abundance_data <- read.csv("Bacteria_abundance_table_Phylum.csv", stringsAsFactors = FALSE)
anova_data <- read.csv("Bacteria_anova_result_Phylum.csv", stringsAsFactors = FALSE)
# 查看数据结构
print("Abundance数据结构:")
str(abundance_data)
print("ANOVA数据结构:")
str(anova_data)
# 查看Taxa列的唯一值数量
print(paste("Abundance数据中的唯一Taxa数量:", length(unique(abundance_data$Taxa))))
print(paste("ANOVA数据中的唯一Taxa数量:", length(unique(anova_data$Taxa))))
# 查看每个植物类型的记录数（应该各有57个Phylum）
print("每个植物类型的记录数:")
table(abundance_data$Risk1)
# 注意：abundance数据中植物类型列名是"Risk1"，ANOVA数据中是"Group"
# 需要分别指定两个数据框中对应的列名
merged_data <- merge(abundance_data, anova_data, 
                     by.x = c("Taxa", "Risk1"), 
                     by.y = c("Taxa", "Group"), 
                     all.x = TRUE)  # 左连接，保留abundance数据的所有行
# 设置Plant的因子顺序，与microeco分析中的group_order一致
merged_data$Risk1 <- factor(merged_data$Risk1, levels = c("1", "2", "3"))
# 查看合并后的数据结构
print("合并后数据结构:")
str(merged_data)
print(paste("合并后数据行数:", nrow(merged_data)))
print("合并后每个植物类型的记录数:")
table(merged_data$Risk1)
# 验证应该仍然是57个唯一的Phylum
print(paste("合并后唯一Taxa数量:", length(unique(merged_data$Taxa))))
# 查看前几行数据
print("合并后数据前10行:")
head(merged_data, 10)
# 检查是否有缺失的ANOVA结果
missing_anova <- sum(is.na(merged_data$Method))
print(paste("缺失ANOVA结果的记录数:", missing_anova))
# 如果有缺失值，显示缺失的记录
if(missing_anova > 0) {
  print("缺失ANOVA结果的记录:")
  print(merged_data[is.na(merged_data$Method), c("Risk1", "Taxa")])
}
# Sort data: group by Taxa and order Plant within each Taxa as Tree -> Shrub -> Grass
#merged_data <- merged_data[order(merged_data$Risk1, -merged_data$Mean), ]
merged_data <- merged_data[order(merged_data$Taxa, merged_data$Risk1), ]
# 保存合并后的数据
write.csv(merged_data, "Bacteria_merged_abundance_anova.csv", row.names = FALSE)
print("合并后的数据已保存为: Bacteria_merged_abundance_anova.csv")
# 可选：创建一个更整洁的汇总表，显示每个Taxa在不同Plant下的显著性
# 按照microeco的group_order顺序排列
summary_table <- merged_data[, c("Risk1", "Taxa", "N", "Mean", "SD", "SE", "Letter", "Significance")]
# 创建一个宽格式的表格，便于比较不同植物类型
library(reshape2)
wide_summary <- dcast(summary_table, Taxa ~ Risk1, value.var = "Mean")
wide_letters <- dcast(summary_table, Taxa ~ Risk1, value.var = "Letter")
print("均值的宽格式表格（前10行）:")
head(wide_summary, 10)
print("显著性字母的宽格式表格（前10行）:")
head(wide_letters, 10)
# 保存汇总表
write.csv(summary_table, "Bacteria_summary_table.csv", row.names = FALSE)
print("汇总表已保存为: Bacteria_summary_table.csv")
#claude4.0 Phylum level sig####
library(dplyr)
library(ggplot2)
library(cowplot)
# 读取数据
merged_df <- read.csv("Bacteria_merged_abundance_anova.csv", stringsAsFactors = FALSE)
# 1. 筛选出具有显著性差异的分类单元（Letter列中有不同字母的Taxa）
sig_taxa <- merged_df %>%
  group_by(Taxa) %>%
  summarise(n_letters = n_distinct(Letter), .groups = 'drop') %>%
  filter(n_letters > 1) %>%
  pull(Taxa)
# 2. 提取这些 Taxa 的记录
plot_df <- merged_df %>%
  filter(Taxa %in% sig_taxa) %>%
  # 简化Taxa名称，去掉前缀
  mutate(Taxa_clean = gsub("d__Bacteria\\|p__", "", Taxa))
# 3. 计算每个 Taxa 的最大组之间差值和置信区间
diff_df <- plot_df %>%
  group_by(Taxa, Taxa_clean) %>%
  summarise(
    max_mean = max(Mean),
    min_mean = min(Mean),
    diff = max_mean - min_mean,
    se_pooled = sqrt(mean(SE^2)),  # 合并标准误
    ci_low = diff - 1.96 * se_pooled,
    ci_high = diff + 1.96 * se_pooled,
    .groups = 'drop'
  )
# 4. 判断显著性水平（根据字母数量）
sig_level <- merged_df %>%
  filter(Taxa %in% sig_taxa) %>%
  group_by(Taxa) %>%
  summarise(
    n_letters = n_distinct(Letter),
    letters = paste(sort(unique(Letter)), collapse = ""),
    .groups = 'drop'
  ) %>%
  mutate(
    stars = case_when(
      n_letters >= 3 ~ "***",  # 3个或更多不同字母
      n_letters == 2 ~ "**",   # 2个不同字母
      TRUE ~ "*"               # 其他情况
    )
  )
diff_df <- left_join(diff_df, sig_level[, c("Taxa", "stars")], by = "Taxa")
# 5. 设置分类顺序（按差值排序，从大到小）
taxa_order <- diff_df$Taxa_clean[order(diff_df$diff, decreasing = TRUE)]
plot_df$Taxa_clean <- factor(plot_df$Taxa_clean, levels = taxa_order)
diff_df$Taxa_clean <- factor(diff_df$Taxa_clean, levels = taxa_order)
# 6. 创建左侧柱状图（比例图）
p1 <- ggplot(plot_df, aes(x = Mean * 100, y = Taxa_clean, fill = Risk1)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  scale_fill_manual(
    values = c("1.Low.risk" = "#D73027", "2.Moderate.risk" = "#4575B4", "3.High.risk" = "#FDB863"),  
    labels = c("1.Low.risk" = "1.Low.risk", "2.Moderate.risk" = "2.Moderate.risk", "3.High.risk" = "3.High.risk")
  ) +
  scale_x_continuous(
    limits = c(0, max(plot_df$Mean * 100) * 1.02),
    expand = c(0, 0)
  ) +
  labs(x = "Proportions(%)", y = "", fill = "") +
  theme_minimal() +
  theme(
    legend.position = "top",
    legend.direction = "horizontal",
    axis.text.y = element_text(size = 10, face = "italic"),
    axis.text.x = element_text(size = 10),
    axis.title.x = element_text(size = 12),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin = margin(5.5, 5.5, 5.5, 5.5, "pt")
  )
# 7. 创建右侧差异图
p2 <- ggplot(diff_df, aes(x = diff * 100, y = Taxa_clean)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", size = 0.5) +
  geom_errorbarh(aes(xmin = ci_low * 100, xmax = ci_high * 100), 
                 height = 0.3, color = "black", size = 0.5) +
  geom_point(color = "#D73027", size = 2.5) +
  geom_text(aes(x = max(ci_high * 100, na.rm = TRUE) * 1.15, label = stars), 
            hjust = 0, size = 4, fontface = "bold") +
  scale_x_continuous(
    limits = c(min(c(diff_df$ci_low * 100, 0), na.rm = TRUE) * 1.1, 
               max(diff_df$ci_high * 100, na.rm = TRUE) * 1.3),
    expand = c(0, 0)
  ) +
  labs(x = "Difference between proportions(%)", y = "") +
  theme_minimal() +
  theme(
    axis.text.y = element_blank(),
    axis.text.x = element_text(size = 10),
    axis.title.x = element_text(size = 12),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin = margin(5.5, 5.5, 5.5, 5.5, "pt")
  )
# 8. 添加置信区间标签
if(nrow(diff_df) > 0) {
  p2 <- p2 + 
    annotate("text", x = max(diff_df$ci_high * 100, na.rm = TRUE) * 0.6, 
             y = length(taxa_order) + 0.8, 
             label = "95% confidence intervals", 
             size = 3.5, hjust = 0.5)
}
# 9. 组合图表
combined_plot <- plot_grid(
  p1, p2, 
  align = "hv", 
  axis = "tb",
  rel_widths = c(1.2, 1),
  ncol = 2
)
# 10. 添加总标题
title <- ggdraw() + 
  draw_label("B", fontface = "bold", size = 16, hjust = 0) +
  theme(plot.margin = margin(0, 0, 0, 7))
final_plot <- plot_grid(
  title, combined_plot,
  ncol = 1,
  rel_heights = c(0.05, 1)
)
# 显示图表
print(final_plot)
ggsave("2.5 Bacteria_sig_Phylum.pdf", final_plot, width = 8, height= 5)
ggsave("2.5 Bacteria_sig_Phylum.png", final_plot, width = 8, height= 5)
# 显示筛选出的显著Taxa信息
cat("显著差异的Taxa数量:", length(sig_taxa), "\n")
if(length(sig_taxa) > 0) {
  cat("显著性水平统计:\n")
  print(sig_level[, c("Taxa", "letters", "stars")])
}
#2.1 Fig.4b Bacteria Phylum level####
#Species significance Phylum level####
# 读取两个CSV文件
abundance_data <- read.csv("Bacteria_abundance_table_Phylum.csv", stringsAsFactors = FALSE)
anova_data <- read.csv("Bacteria_anova_result_Phylum.csv", stringsAsFactors = FALSE)
# 查看数据结构
print("Abundance数据结构:")
str(abundance_data)
print("ANOVA数据结构:")
str(anova_data)
# 查看Taxa列的唯一值数量
print(paste("Abundance数据中的唯一Taxa数量:", length(unique(abundance_data$Taxa))))
print(paste("ANOVA数据中的唯一Taxa数量:", length(unique(anova_data$Taxa))))
# 查看每个植物类型的记录数（应该各有57个Phylum）
print("每个植物类型的记录数:")
table(abundance_data$Risk1)
# 注意：abundance数据中植物类型列名是"Risk1"，ANOVA数据中是"Group"
# 需要分别指定两个数据框中对应的列名
merged_data <- merge(abundance_data, anova_data, 
                     by.x = c("Taxa", "Risk1"), 
                     by.y = c("Taxa", "Group"), 
                     all.x = TRUE)  # 左连接，保留abundance数据的所有行
# 设置Plant的因子顺序，与microeco分析中的group_order一致
merged_data$Risk1 <- factor(merged_data$Risk1, levels = c("1.Low.risk","2.Moderate.risk","3.High.risk"))
# 查看合并后的数据结构
print("合并后数据结构:")
str(merged_data)
print(paste("合并后数据行数:", nrow(merged_data)))
print("合并后每个植物类型的记录数:")
table(merged_data$Risk1)
# 验证应该仍然是57个唯一的Phylum
print(paste("合并后唯一Taxa数量:", length(unique(merged_data$Taxa))))
# 查看前几行数据
print("合并后数据前10行:")
head(merged_data, 10)
# 检查是否有缺失的ANOVA结果
missing_anova <- sum(is.na(merged_data$Method))
print(paste("缺失ANOVA结果的记录数:", missing_anova))
# 如果有缺失值，显示缺失的记录
if(missing_anova > 0) {
  print("缺失ANOVA结果的记录:")
  print(merged_data[is.na(merged_data$Method), c("Risk1", "Taxa")])
}
# Sort data: group by Taxa and order Plant within each Taxa as Tree -> Shrub -> Grass
#merged_data <- merged_data[order(merged_data$Risk1, -merged_data$Mean), ]
merged_data <- merged_data[order(merged_data$Taxa, merged_data$Risk1), ]
# 保存合并后的数据
write.csv(merged_data, "Bacteria_merged_abundance_anova.csv", row.names = FALSE)
print("合并后的数据已保存为: Bacteria_merged_abundance_anova.csv")
# 可选：创建一个更整洁的汇总表，显示每个Taxa在不同Plant下的显著性
# 按照microeco的group_order顺序排列
summary_table <- merged_data[, c("Risk1", "Taxa", "N", "Mean", "SD", "SE", "Letter", "Significance")]
# 创建一个宽格式的表格，便于比较不同植物类型
library(reshape2)
wide_summary <- dcast(summary_table, Taxa ~ Risk1, value.var = "Mean")
wide_letters <- dcast(summary_table, Taxa ~ Risk1, value.var = "Letter")
print("均值的宽格式表格（前10行）:")
head(wide_summary, 10)
print("显著性字母的宽格式表格（前10行）:")
head(wide_letters, 10)
# 保存汇总表
write.csv(summary_table, "Bacteria_summary_Phylum_table.csv", row.names = FALSE)
print("汇总表已保存为: Bacteria_summary_Phylum_table.csv")
#claude4.0+gpt5 Phylum level sig####
library(dplyr)
library(ggplot2)
library(cowplot)
# 读取数据
merged_df <- read.csv("Bacteria_merged_abundance_anova.csv", stringsAsFactors = FALSE)
# 1. 筛选出具有显著性差异的分类单元（Letter列中有不同字母的Taxa）
sig_taxa <- merged_df %>%
  group_by(Taxa) %>%
  summarise(n_letters = n_distinct(Letter), .groups = 'drop') %>%
  filter(n_letters > 1) %>%
  pull(Taxa)
# 2. 提取这些 Taxa 的记录
plot_df <- merged_df %>%
  filter(Taxa %in% sig_taxa) %>%
  mutate(Taxa_clean = gsub("d__Bacteria\\|p__", "", Taxa))
# 3. 计算差值和置信区间
diff_df <- plot_df %>%
  group_by(Taxa, Taxa_clean) %>%
  summarise(
    max_mean = max(Mean),
    min_mean = min(Mean),
    diff = max_mean - min_mean,
    se_pooled = sqrt(mean(SE^2)),
    ci_low = diff - 1.96 * se_pooled,
    ci_high = diff + 1.96 * se_pooled,
    .groups = 'drop'
  )
# 4. 判断显著性水平
sig_level <- merged_df %>%
  filter(Taxa %in% sig_taxa) %>%
  group_by(Taxa) %>%
  summarise(
    n_letters = n_distinct(Letter),
    letters = paste(sort(unique(Letter)), collapse = ""),
    .groups = 'drop'
  ) %>%
  mutate(
    stars = case_when(
      n_letters >= 3 ~ "***",
      n_letters == 2 ~ "**",
      TRUE ~ "*"
    )
  )
diff_df <- left_join(diff_df, sig_level[, c("Taxa", "stars")], by = "Taxa")
# 5. 设置分类顺序
taxa_order <- diff_df$Taxa_clean[order(diff_df$diff, decreasing = TRUE)]
plot_df$Taxa_clean <- factor(plot_df$Taxa_clean, levels = taxa_order)
diff_df$Taxa_clean <- factor(diff_df$Taxa_clean, levels = taxa_order)
# 6. 左图
p1 <- ggplot(plot_df, aes(x = Mean * 100, y = Taxa_clean, fill = Risk1)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  # 在柱子上加显著性字母
  geom_text(
    aes(label = Letter),
    position = position_dodge(width = 0.8),
    vjust = -0.3,   # 控制字母与柱子顶端的距离
    size = 9 * 0.35 # 相当于 9号字体
  ) +
  scale_fill_manual(
    values = c("1.Low.risk" = "#D73027", "2.Moderate.risk" = "#4575B4", "3.High.risk" = "#FDB863"),  
    labels = c("1.Low.risk" = "1.Low.risk", "2.Moderate.risk" = "2.Moderate.risk", "3.High.risk" = "3.High.risk")
  ) +
  scale_x_continuous(
    limits = c(0, max(plot_df$Mean * 100) * 1.15),  # 给字母留点空间
    expand = c(0, 0)
  ) +
  labs(x = "Proportions(%)", y = "", fill = "") +
  theme_minimal(base_size = 9) +   # 全局字号设置为 9
  theme(
    legend.position = "top",
    legend.direction = "horizontal",
    axis.text.y = element_text(face = "italic"),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin = margin(5.5, 5.5, 5.5, 5.5, "pt")
  )
# 7. 右图
p2 <- ggplot(diff_df, aes(x = diff * 100, y = Taxa_clean)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", size = 0.5) +
  geom_errorbarh(aes(xmin = ci_low * 100, xmax = ci_high * 100),
                 height = 0.15, color = "black", size = 0.4) +
  geom_point(color = "#D73027", size = 2) +
  geom_text(aes(x = max(ci_high * 100, na.rm = TRUE) * 1.1, label = stars),
            hjust = 0, size = 9 * 0.35, fontface = "bold") +  # 相当于 9 号
  scale_x_continuous(
    limits = c(min(c(diff_df$ci_low * 100, 0), na.rm = TRUE) * 1.1,
               max(diff_df$ci_high * 100, na.rm = TRUE) * 1.25),
    expand = c(0, 0)
  ) +
  labs(x = "Difference between proportions(%)", y = "") +
  theme_minimal(base_size = 9) +
  theme(
    axis.text.y = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin = margin(5.5, 10, 5.5, 5.5, "pt")
  )
# 8. CI 标签
if(nrow(diff_df) > 0) {
  p2 <- p2 +
    annotate("text", x = max(diff_df$ci_high * 100, na.rm = TRUE) * 0.6,
             y = length(taxa_order) + 0.8,
             label = "95% confidence intervals",
             size = 9 * 0.35, hjust = 0.5)
}
# 9. 组合图
combined_plot <- plot_grid(
  p1, p2,
  align = "h",
  rel_widths = c(2.5, 1),
  ncol = 2
)
# 10. 标题
title <- ggdraw() +
  draw_label("B", fontface = "bold", size = 9, hjust = 0) +
  theme(plot.margin = margin(0, 0, 0, 7))
final_plot <- plot_grid(
  title, combined_plot,
  ncol = 1,
  rel_heights = c(0.05, 1)
)
# 保存
print(final_plot)
ggsave("2.5 Bacteria_sig_Phylum.pdf", final_plot, width = 4, height = 5)
ggsave("2.5 Bacteria_sig_Phylum.png", final_plot, width = 4, height = 5)
# 显著Taxa统计
cat("显著差异的Taxa数量:", length(sig_taxa), "\n")
if(length(sig_taxa) > 0) {
  cat("显著性水平统计:\n")
  print(sig_level[, c("Taxa", "letters", "stars")])
}
#2.2 Genus level####
#Species significance Genus level####
# 读取两个CSV文件
abundance_data <- read.csv("Bacteria_abundance_table_Genus.csv", stringsAsFactors = FALSE)
anova_data <- read.csv("Bacteria_anova_result_Genus.csv", stringsAsFactors = FALSE)
# 查看数据结构
print("Abundance数据结构:")
str(abundance_data)
print("ANOVA数据结构:")
str(anova_data)
# 查看Taxa列的唯一值数量
print(paste("Abundance数据中的唯一Taxa数量:", length(unique(abundance_data$Taxa))))
print(paste("ANOVA数据中的唯一Taxa数量:", length(unique(anova_data$Taxa))))
# 查看每个植物类型的记录数（应该各有57个Genus）
print("每个植物类型的记录数:")
table(abundance_data$Risk1)
# 注意：abundance数据中植物类型列名是"Risk1"，ANOVA数据中是"Group"
# 需要分别指定两个数据框中对应的列名
merged_data <- merge(abundance_data, anova_data, 
                     by.x = c("Taxa", "Risk1"), 
                     by.y = c("Taxa", "Group"), 
                     all.x = TRUE)  # 左连接，保留abundance数据的所有行
# 设置Plant的因子顺序，与microeco分析中的group_order一致
merged_data$Risk1 <- factor(merged_data$Risk1, levels = c("1.Low.risk","2.Moderate.risk","3.High.risk"))
# 查看合并后的数据结构
print("合并后数据结构:")
str(merged_data)
print(paste("合并后数据行数:", nrow(merged_data)))
print("合并后每个植物类型的记录数:")
table(merged_data$Risk1)
# 验证应该仍然是57个唯一的Genus
print(paste("合并后唯一Taxa数量:", length(unique(merged_data$Taxa))))
# 查看前几行数据
print("合并后数据前10行:")
head(merged_data, 10)
# 检查是否有缺失的ANOVA结果
missing_anova <- sum(is.na(merged_data$Method))
print(paste("缺失ANOVA结果的记录数:", missing_anova))
# 如果有缺失值，显示缺失的记录
if(missing_anova > 0) {
  print("缺失ANOVA结果的记录:")
  print(merged_data[is.na(merged_data$Method), c("Risk1", "Taxa")])
}
# Sort data: group by Taxa and order Plant within each Taxa as Tree -> Shrub -> Grass
#merged_data <- merged_data[order(merged_data$Risk1, -merged_data$Mean), ]
merged_data <- merged_data[order(merged_data$Taxa, merged_data$Risk1), ]
# 保存合并后的数据
write.csv(merged_data, "Bacteria_merged_abundance_anova.csv", row.names = FALSE)
print("合并后的数据已保存为: Bacteria_merged_abundance_anova.csv")
# 可选：创建一个更整洁的汇总表，显示每个Taxa在不同Plant下的显著性
# 按照microeco的group_order顺序排列
summary_table <- merged_data[, c("Risk1", "Taxa", "N", "Mean", "SD", "SE", "Letter", "Significance")]
# 创建一个宽格式的表格，便于比较不同植物类型
library(reshape2)
wide_summary <- dcast(summary_table, Taxa ~ Risk1, value.var = "Mean")
wide_letters <- dcast(summary_table, Taxa ~ Risk1, value.var = "Letter")
print("均值的宽格式表格（前10行）:")
head(wide_summary, 10)
print("显著性字母的宽格式表格（前10行）:")
head(wide_letters, 10)
# 保存汇总表
write.csv(summary_table, "Bacteria_summary_Genus_table.csv", row.names = FALSE)
print("汇总表已保存为: Bacteria_summary_Genus_table.csv")
#claude4.0+gpt5 Genus level sig####
library(dplyr)
library(ggplot2)
library(cowplot)
# 读取数据
merged_df <- read.csv("Bacteria_merged_abundance_anova.csv", stringsAsFactors = FALSE)
# 1. 筛选出具有显著性差异的分类单元（Letter列中有不同字母的Taxa）
sig_taxa <- merged_df %>%
  group_by(Taxa) %>%
  summarise(n_letters = n_distinct(Letter), .groups = 'drop') %>%
  filter(n_letters > 1) %>%
  pull(Taxa)
# 2. 提取这些 Taxa 的记录
plot_df <- merged_df %>%
  filter(Taxa %in% sig_taxa) %>%
  mutate(Taxa_clean = gsub("d__Bacteria\\|p__", "", Taxa))
# 3. 计算差值和置信区间
diff_df <- plot_df %>%
  group_by(Taxa, Taxa_clean) %>%
  summarise(
    max_mean = max(Mean),
    min_mean = min(Mean),
    diff = max_mean - min_mean,
    se_pooled = sqrt(mean(SE^2)),
    ci_low = diff - 1.96 * se_pooled,
    ci_high = diff + 1.96 * se_pooled,
    .groups = 'drop'
  )
# 4. 判断显著性水平
sig_level <- merged_df %>%
  filter(Taxa %in% sig_taxa) %>%
  group_by(Taxa) %>%
  summarise(
    n_letters = n_distinct(Letter),
    letters = paste(sort(unique(Letter)), collapse = ""),
    .groups = 'drop'
  ) %>%
  mutate(
    stars = case_when(
      n_letters >= 3 ~ "***",
      n_letters == 2 ~ "**",
      TRUE ~ "*"
    )
  )
diff_df <- left_join(diff_df, sig_level[, c("Taxa", "stars")], by = "Taxa")
# 5. 设置分类顺序
taxa_order <- diff_df$Taxa_clean[order(diff_df$diff, decreasing = TRUE)]
plot_df$Taxa_clean <- factor(plot_df$Taxa_clean, levels = taxa_order)
diff_df$Taxa_clean <- factor(diff_df$Taxa_clean, levels = taxa_order)
# 6. 左图
p1 <- ggplot(plot_df, aes(x = Mean * 100, y = Taxa_clean, fill = Risk1)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  # 在柱子上加显著性字母
  geom_text(
    aes(label = Letter),
    position = position_dodge(width = 0.8),
    vjust = -0.3,   # 控制字母与柱子顶端的距离
    size = 9 * 0.35 # 相当于 9号字体
  ) +
  scale_fill_manual(
    values = c("1.Low.risk" = "#D73027", "2.Moderate.risk" = "#4575B4", "3.High.risk" = "#FDB863"),  
    labels = c("1.Low.risk" = "1.Low.risk", "2.Moderate.risk" = "2.Moderate.risk", "3.High.risk" = "3.High.risk")
  ) +
  scale_x_continuous(
    limits = c(0, max(plot_df$Mean * 100) * 1.15),  # 给字母留点空间
    expand = c(0, 0)
  ) +
  labs(x = "Proportions(%)", y = "", fill = "") +
  theme_minimal(base_size = 9) +   # 全局字号设置为 9
  theme(
    legend.position = "top",
    legend.direction = "horizontal",
    axis.text.y = element_text(face = "italic"),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin = margin(5.5, 5.5, 5.5, 5.5, "pt")
  )
# 7. 右图
p2 <- ggplot(diff_df, aes(x = diff * 100, y = Taxa_clean)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", size = 0.5) +
  geom_errorbarh(aes(xmin = ci_low * 100, xmax = ci_high * 100),
                 height = 0.15, color = "black", size = 0.4) +
  geom_point(color = "#D73027", size = 2) +
  geom_text(aes(x = max(ci_high * 100, na.rm = TRUE) * 1.1, label = stars),
            hjust = 0, size = 9 * 0.35, fontface = "bold") +  # 相当于 9 号
  scale_x_continuous(
    limits = c(min(c(diff_df$ci_low * 100, 0), na.rm = TRUE) * 1.1,
               max(diff_df$ci_high * 100, na.rm = TRUE) * 1.25),
    expand = c(0, 0)
  ) +
  labs(x = "Difference between proportions(%)", y = "") +
  theme_minimal(base_size = 9) +
  theme(
    axis.text.y = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin = margin(5.5, 10, 5.5, 5.5, "pt")
  )
# 8. CI 标签
if(nrow(diff_df) > 0) {
  p2 <- p2 +
    annotate("text", x = max(diff_df$ci_high * 100, na.rm = TRUE) * 0.6,
             y = length(taxa_order) + 0.8,
             label = "95% confidence intervals",
             size = 9 * 0.35, hjust = 0.5)
}
# 9. 组合图
combined_plot <- plot_grid(
  p1, p2,
  align = "h",
  rel_widths = c(2.5, 1),
  ncol = 2
)
# 10. 标题
title <- ggdraw() +
  draw_label("B", fontface = "bold", size = 9, hjust = 0) +
  theme(plot.margin = margin(0, 0, 0, 7))

final_plot <- plot_grid(
  title, combined_plot,
  ncol = 1,
  rel_heights = c(0.05, 1)
)
# 保存
print(final_plot)
ggsave("2.5 Bacteria_sig_Genus.pdf", final_plot, width = 4, height = 5)
ggsave("2.5 Bacteria_sig_Genus.png", final_plot, width = 4, height = 5)
# 显著Taxa统计
cat("显著差异的Taxa数量:", length(sig_taxa), "\n")
if(length(sig_taxa) > 0) {
  cat("显著性水平统计:\n")
  print(sig_level[, c("Taxa", "letters", "stars")])
}
#2.3 Fig.5b Bacteria Order level####
#Species significance Order level####
# 读取两个CSV文件
abundance_data <- read.csv("Bacteria_abundance_table_Order.csv", stringsAsFactors = FALSE)
anova_data <- read.csv("Bacteria_anova_result_Order.csv", stringsAsFactors = FALSE)
# 查看数据结构
print("Abundance数据结构:")
str(abundance_data)
print("ANOVA数据结构:")
str(anova_data)
# 查看Taxa列的唯一值数量
print(paste("Abundance数据中的唯一Taxa数量:", length(unique(abundance_data$Taxa))))
print(paste("ANOVA数据中的唯一Taxa数量:", length(unique(anova_data$Taxa))))
# 查看每个植物类型的记录数（应该各有57个Order）
print("每个植物类型的记录数:")
table(abundance_data$Risk1)
# 注意：abundance数据中植物类型列名是"Risk1"，ANOVA数据中是"Group"
# 需要分别指定两个数据框中对应的列名
merged_data <- merge(abundance_data, anova_data, 
                     by.x = c("Taxa", "Risk1"), 
                     by.y = c("Taxa", "Group"), 
                     all.x = TRUE)  # 左连接，保留abundance数据的所有行
# 设置Plant的因子顺序，与microeco分析中的group_order一致
merged_data$Risk1 <- factor(merged_data$Risk1, levels = c("1.Low.risk","2.Moderate.risk","3.High.risk"))
# 查看合并后的数据结构
print("合并后数据结构:")
str(merged_data)
print(paste("合并后数据行数:", nrow(merged_data)))
print("合并后每个植物类型的记录数:")
table(merged_data$Risk1)
# 验证应该仍然是57个唯一的Order
print(paste("合并后唯一Taxa数量:", length(unique(merged_data$Taxa))))
# 查看前几行数据
print("合并后数据前10行:")
head(merged_data, 10)
# 检查是否有缺失的ANOVA结果
missing_anova <- sum(is.na(merged_data$Method))
print(paste("缺失ANOVA结果的记录数:", missing_anova))
# 如果有缺失值，显示缺失的记录
if(missing_anova > 0) {
  print("缺失ANOVA结果的记录:")
  print(merged_data[is.na(merged_data$Method), c("Risk1", "Taxa")])
}
# Sort data: group by Taxa and order Plant within each Taxa as Tree -> Shrub -> Grass
#merged_data <- merged_data[order(merged_data$Risk1, -merged_data$Mean), ]
merged_data <- merged_data[order(merged_data$Taxa, merged_data$Risk1), ]
# 保存合并后的数据
write.csv(merged_data, "Bacteria_merged_abundance_anova.csv", row.names = FALSE)
print("合并后的数据已保存为: Bacteria_merged_abundance_anova.csv")
# 可选：创建一个更整洁的汇总表，显示每个Taxa在不同Plant下的显著性
# 按照microeco的group_order顺序排列
summary_table <- merged_data[, c("Risk1", "Taxa", "N", "Mean", "SD", "SE", "Letter", "Significance")]
# 创建一个宽格式的表格，便于比较不同植物类型
library(reshape2)
wide_summary <- dcast(summary_table, Taxa ~ Risk1, value.var = "Mean")
wide_letters <- dcast(summary_table, Taxa ~ Risk1, value.var = "Letter")
print("均值的宽格式表格（前10行）:")
head(wide_summary, 10)
print("显著性字母的宽格式表格（前10行）:")
head(wide_letters, 10)
# 保存汇总表
write.csv(summary_table, "Bacteria_summary_Order_table.csv", row.names = FALSE)
print("汇总表已保存为: Bacteria_summary_Order_table.csv")
#claude4.0+gpt5 Order level sig####
library(dplyr)
library(ggplot2)
library(cowplot)
# 读取数据
merged_df <- read.csv("Bacteria_merged_abundance_anova.csv", stringsAsFactors = FALSE)
# 1. 筛选出具有显著性差异的分类单元（Letter列中有不同字母的Taxa）
sig_taxa <- merged_df %>%
  group_by(Taxa) %>%
  summarise(n_letters = n_distinct(Letter), .groups = 'drop') %>%
  filter(n_letters > 1) %>%
  pull(Taxa)
# 2. 提取这些 Taxa 的记录
plot_df <- merged_df %>%
  filter(Taxa %in% sig_taxa) %>%
  mutate(Taxa_clean = gsub("d__Bacteria\\|p__", "", Taxa))
# 3. 计算差值和置信区间
diff_df <- plot_df %>%
  group_by(Taxa, Taxa_clean) %>%
  summarise(
    max_mean = max(Mean),
    min_mean = min(Mean),
    diff = max_mean - min_mean,
    se_pooled = sqrt(mean(SE^2)),
    ci_low = diff - 1.96 * se_pooled,
    ci_high = diff + 1.96 * se_pooled,
    .groups = 'drop'
  )
# 4. 判断显著性水平
sig_level <- merged_df %>%
  filter(Taxa %in% sig_taxa) %>%
  group_by(Taxa) %>%
  summarise(
    n_letters = n_distinct(Letter),
    letters = paste(sort(unique(Letter)), collapse = ""),
    .groups = 'drop'
  ) %>%
  mutate(
    stars = case_when(
      n_letters >= 3 ~ "***",
      n_letters == 2 ~ "**",
      TRUE ~ "*"
    )
  )
diff_df <- left_join(diff_df, sig_level[, c("Taxa", "stars")], by = "Taxa")
# 5. 设置分类顺序
taxa_order <- diff_df$Taxa_clean[order(diff_df$diff, decreasing = TRUE)]
plot_df$Taxa_clean <- factor(plot_df$Taxa_clean, levels = taxa_order)
diff_df$Taxa_clean <- factor(diff_df$Taxa_clean, levels = taxa_order)
# 6. 左图
p1 <- ggplot(plot_df, aes(x = Mean * 100, y = Taxa_clean, fill = Risk1)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  # 在柱子上加显著性字母
  geom_text(
    aes(label = Letter),
    position = position_dodge(width = 0.8),
    vjust = -0.3,   # 控制字母与柱子顶端的距离
    size = 9 * 0.35 # 相当于 9号字体
  ) +
  scale_fill_manual(
    values = c("1.Low.risk" = "#D73027", "2.Moderate.risk" = "#4575B4", "3.High.risk" = "#FDB863"),  
    labels = c("1.Low.risk" = "1.Low.risk", "2.Moderate.risk" = "2.Moderate.risk", "3.High.risk" = "3.High.risk")
  ) +
  scale_x_continuous(
    limits = c(0, max(plot_df$Mean * 100) * 1.15),  # 给字母留点空间
    expand = c(0, 0)
  ) +
  labs(x = "Proportions(%)", y = "", fill = "") +
  theme_minimal(base_size = 9) +   # 全局字号设置为 9
  theme(
    legend.position = "top",
    legend.direction = "horizontal",
    axis.text.y = element_text(face = "italic"),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin = margin(5.5, 5.5, 5.5, 5.5, "pt")
  )
# 7. 右图
p2 <- ggplot(diff_df, aes(x = diff * 100, y = Taxa_clean)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", size = 0.5) +
  geom_errorbarh(aes(xmin = ci_low * 100, xmax = ci_high * 100),
                 height = 0.15, color = "black", size = 0.4) +
  geom_point(color = "#D73027", size = 2) +
  geom_text(aes(x = max(ci_high * 100, na.rm = TRUE) * 1.1, label = stars),
            hjust = 0, size = 9 * 0.35, fontface = "bold") +  # 相当于 9 号
  scale_x_continuous(
    limits = c(min(c(diff_df$ci_low * 100, 0), na.rm = TRUE) * 1.1,
               max(diff_df$ci_high * 100, na.rm = TRUE) * 1.25),
    expand = c(0, 0)
  ) +
  labs(x = "Difference between proportions(%)", y = "") +
  theme_minimal(base_size = 9) +
  theme(
    axis.text.y = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin = margin(5.5, 10, 5.5, 5.5, "pt")
  )
# 8. CI 标签
if(nrow(diff_df) > 0) {
  p2 <- p2 +
    annotate("text", x = max(diff_df$ci_high * 100, na.rm = TRUE) * 0.6,
             y = length(taxa_order) + 0.8,
             label = "95% confidence intervals",
             size = 9 * 0.35, hjust = 0.5)
}
# 9. 组合图
combined_plot <- plot_grid(
  p1, p2,
  align = "h",
  rel_widths = c(2.5, 1),
  ncol = 2
)
# 10. 标题
title <- ggdraw() +
  draw_label("B", fontface = "bold", size = 9, hjust = 0) +
  theme(plot.margin = margin(0, 0, 0, 7))
final_plot <- plot_grid(
  title, combined_plot,
  ncol = 1,
  rel_heights = c(0.05, 1)
)
# 保存
print(final_plot)
ggsave("2.5 Bacteria_sig_Order.pdf", final_plot, width = 8, height = 5)
ggsave("2.5 Bacteria_sig_Order.png", final_plot, width = 8, height = 5)
# 显著Taxa统计
cat("显著差异的Taxa数量:", length(sig_taxa), "\n")
if(length(sig_taxa) > 0) {
  cat("显著性水平统计:\n")
  print(sig_level[, c("Taxa", "letters", "stars")])
}
#ANCOM-BC2 一组进行比较，选出显著差异####
#ancombc2 只能进行两两比较 group 里面有 Tree Shrub Grass 三种类型
#Fig.6a&b&c Bacteria ancombc2批量进行两两比较全部注释####
# 1. Load necessary libraries
library(microeco)
library(ggplot2)
library(ggrepel)

# 2. Prepare the dataset for analysis
# Clone the original dataset object (assuming 'mt' is your microtable object)
Bacteria <- clone(mt)
# Filter the taxa table to include only Bacteria
Bacteria$tax_table <- subset(Bacteria$tax_table, Domain == "d__Bacteria")
# Tidy the dataset after filtering
Bacteria$tidy_dataset()
mt_sub <- Bacteria$clone()

# Define the three pairwise comparisons
comparisons <- list(
  c("1.Low.risk", "3.High.risk"),
  c("1.Low.risk", "2.Moderate.risk"),
  c("2.Moderate.risk", "3.High.risk")
)

# Initialize a list to store the ANCOM-BC2 results
t_results <- list()

# 3. Perform pairwise differential abundance analysis using a loop
for (comp in comparisons) {
  # Create a temporary subset for the current comparison
  mt_temp <- mt_sub$clone()
  mt_temp$sample_table <- mt_temp$sample_table[mt_temp$sample_table$Risk1 %in% comp, ]
  mt_temp$otu_table <- mt_temp$otu_table[, rownames(mt_temp$sample_table)]
  
  # Run ANCOM-BC2 on the subsetted data
  t_result <- trans_diff$new(
    dataset = mt_temp,
    method = "ancombc2",
    group = "Risk1",
    taxa_level = "Genus",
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
  res$Significance[res$P.adj < padj_thresh & res$lfc > lfc_thresh] <- down_label  # sign fix 20261230: CSAI lfc > 0 = other (right, non-reference) group
  res$Significance[res$P.adj < padj_thresh & res$lfc < -lfc_thresh] <- up_label  # sign fix 20261230: CSAI lfc < 0 = base (left, reference) group
  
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

#Fig.6a&b&c Bacteria ancombc2批量只显示上调和下调各自前 5 个显著差异的分类单元（按 log2FC 的绝对值排序)####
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
  c("1.Low.risk", "3.High.risk"),
  c("1.Low.risk", "2.Moderate.risk"),
  c("2.Moderate.risk", "3.High.risk")
)
# Initialize a list to store the ANCOM-BC2 results
t_results <- list()
# 3. Perform pairwise differential abundance analysis using a loop
for (comp in comparisons) {
  # Create a temporary subset for the current comparison
  mt_temp <- mt_sub$clone()
  mt_temp$sample_table <- mt_temp$sample_table[mt_temp$sample_table$Risk1 %in% comp, ]
  mt_temp$otu_table <- mt_temp$otu_table[, rownames(mt_temp$sample_table)]
  # Run ANCOM-BC2 on the subsetted data
  t_result <- trans_diff$new(
    dataset = mt_temp,
    method = "ancombc2",
    group = "Risk1",
    taxa_level = "Genus",
    filter_thres = 0.0000001
  )
  # Store the results with a clear name (e.g., "Tree_vs_Shrub")
  t_results[[paste(comp[1], comp[2], sep = "_vs_")]] <- t_result
}
# 4. Define a custom function to generate and save volcano plots
plot_volcano_label <- function(trans_diff_obj, base, other, 
                               padj_thresh = 0.05, lfc_thresh = 0.3,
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
  
  # Calculate -log10(FDR)
  res$negLogP <- -log10(res$P.adj + 1e-10)
  
  # Define labels
  up_label <- paste("Upregulated (", base, ">", other, ")", sep = "")
  down_label <- paste("Downregulated (", base, "<", other, ")", sep = "")
  ns_label <- "Not significant"
  
  # Assign categories
  res$Significance <- ns_label
  res$Significance[res$P.adj < padj_thresh & res$lfc > lfc_thresh] <- down_label  # sign fix 20261230: CSAI lfc > 0 = other (right, non-reference) group
  res$Significance[res$P.adj < padj_thresh & res$lfc < -lfc_thresh] <- up_label  # sign fix 20261230: CSAI lfc < 0 = base (left, reference) group
  
  # Count numbers
  up_count <- sum(res$Significance == up_label, na.rm = TRUE)
  down_count <- sum(res$Significance == down_label, na.rm = TRUE)
  total_count <- nrow(res)
  
  # --- 只显示上调和下调各自前5个 ---
  res$label <- ""
  sig_res <- res[res$Significance != ns_label, ]
  if (nrow(sig_res) > 0) {
    # Upregulated
    up_sig <- sig_res[sig_res$Significance == up_label, ]
    up_sig <- up_sig[order(abs(up_sig$lfc), decreasing = TRUE), ]
    top_up <- head(up_sig, 5)
    
    # Downregulated
    down_sig <- sig_res[sig_res$Significance == down_label, ]
    down_sig <- down_sig[order(abs(down_sig$lfc), decreasing = TRUE), ]
    top_down <- head(down_sig, 5)
    
    # Combine
    top_taxa <- rbind(top_up, top_down)
    res$label[match(top_taxa$Taxa, res$Taxa)] <- top_taxa$Taxa
  }
  # --------------------------------
  
  # Colors & shapes
  shape_values <- c(24, 21, 25) # Up-tri, circle, down-tri
  fill_values <- c("#FF4500", "grey", "#1E90FF")
  color_values <- c("#FF4500", "grey20", "#1E90FF")
  names(shape_values) <- names(fill_values) <- names(color_values) <- c(up_label, ns_label, down_label)
  
  # Plot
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
  
  # Save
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
# 6. Combine picture
library(patchwork) # 用来拼图
# Generate and save the volcano plots for all three comparisons
plot_list <- list()
for (comp in names(t_results)) {
  comparison <- strsplit(comp, "_vs_")[[1]]
  base <- comparison[1]
  other <- comparison[2]
  p <- plot_volcano_label(
    t_results[[comp]], base, other, 
    padj_thresh = 0.05, lfc_thresh = 0.3, 
    output_prefix = "volcano"
  ) +
    theme(legend.position = "bottom") # legend 移到底部
  plot_list[[comp]] <- p
}
# 确保顺序：Low vs High, Low vs Moderate, Moderate vs High
order_comp <- c(
  "1.Low.risk_vs_2.Moderate.risk",
  "1.Low.risk_vs_3.High.risk", 
  "2.Moderate.risk_vs_3.High.risk")
plot_list <- plot_list[order_comp]
# 用 patchwork 横向排列
combined_plot <- plot_list[[1]] + plot_list[[2]] + plot_list[[3]] +
  plot_layout(ncol = 3, guides = "collect") &
  theme(legend.position = "bottom")
# 保存合并大图
ggsave("Bacteria_volcano_combined.png", plot = combined_plot, 
       width = 8, height = 4.5, dpi = 300)
ggsave("Bacteria_volcano_combined.pdf", plot = combined_plot, 
       width = 8, height = 4.5)

##########################################################
#########-----Archaea Green Space Plant type----##########
#3.Archaea group####
Archaea<-clone(mt)
Archaea$tax_table <- subset(Archaea $tax_table, Domain == "d__Archaea")
Archaea$tidy_dataset()
Archaea 
Archaea$cal_abund()
class(Archaea$taxa_abund)
Archaea$save_abund(dirpath = "Archaea_abund")
Archaea$cal_alphadiv(PD = FALSE)
# return alpha_diversity in the object
class(Archaea$alpha_diversity)
# save alpha_diversity to a directory
Archaea$save_alphadiv(dirpath = "Archaea_alpha_diversity")
#beta diversity
Archaea$cal_betadiv(unifrac = F)
# return beta_diversity list in the object
class(Archaea$beta_diversity)
# save beta_diversity to a directory
Archaea$save_betadiv(dirpath = "Archaea_beta_diversity")
#3.Archaea venn####
tmp <- Archaea$merge_samples("Risk1")
t13 <- trans_venn$new(tmp, ratio = "seqratio")
g9<-t13$plot_venn()
g9
ggsave("3.1.venn_groupArchaea.pdf", g9, width = 16, height = 10)
ggsave("3.1.venn_groupArchaea.png", g9, width = 16, height = 10)
#3.Archaea a diversity####
t14 <- trans_alpha$new(dataset = Archaea, group = "Risk1")
t14$cal_diff(method = "anova", formula = "Risk1")
head(t14$res_diff)
t14$cal_diff(method = "wilcox")
t14$cal_diff(method = "anova")
p1<-t14$plot_alpha(measure = "Chao1", shape = "Risk1", add = "jitter", y_start = 0.1, y_increase = 0.1)
p2<-t14$plot_alpha(measure = "Fisher", shape = "Risk1", add = "jitter", y_start = 0.1, y_increase = 0.1)
p3<-t14$plot_alpha(measure = "Shannon", shape = "Risk1", add = "jitter", y_start = 0.1, y_increase = 0.1)
p4<-t14$plot_alpha(measure = "Simpson", shape = "Risk1", add = "jitter", y_start = 0.1, y_increase = 0.1)
combined_plot <- ggarrange(p1, p2, p3, p4, 
                           labels = c("A", "B", "C", "D"), # ????????????
                           ncol = 2, nrow = 2) # ??????????????????
combined_plot
ggsave("3.2 a_diversity_groupArchaea.pdf", combined_plot, width = 16, height = 10)
ggsave("3.2 a_diversity_groupArchaea.png", combined_plot, width = 16, height = 10)
#3.Archaea b diversity-PCoA####
library(microeco)
library(magrittr)
library(ggplot2)
library(aplot)
library(scales) # 用于 number_format
# Clone dataset and perform PCoA
dataset <- clone(Archaea)
t1 <- trans_beta$new(dataset = dataset, group = "Risk1", measure = "bray")
t1$cal_ordination(method = "PCoA")
# Extract axis scores and perform differential testing
tmp <- t1$res_ordination$scores
t1$res_ordination$eig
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
x_lim <- range(tmp[, 1]) * 1.3
y_lim <- range(tmp[, 2]) * 1.3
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
ggsave("3.3 β_diversity_PCoA_Archaea.pdf", g1, width = 5, height= 4)
ggsave("3.3 β_diversity_PCoA_Archaea.png", g1, width = 5, height= 4)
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
ggsave("3.2 β_diversity_box_Archaea.pdf", g2, width = 5, height= 4)
ggsave("3.2 β_diversity_box_Archaea.png", g2, width = 5, height= 4)
tmp <- clone(Archaea)
tmp$sample_table %<>% subset(Risk1 %in% c("1.Low.risk","2.Moderate.risk","3.High.risk"))
tmp$tidy_dataset()
t1 <- trans_beta$new(dataset = tmp, group = "Risk1")
g10<-t1$plot_clustering(group = "Risk1", replace_name = c("Risk1"))
g10
ggsave("3.4 distence_Archaea.pdf", g10, width = 16, height= 10)
ggsave("3.4 distence_Archaea.png", g10, width = 16, height= 10)
#3.Abundance####
#p Conditons.T
t7 <- trans_abund$new(dataset = Archaea, taxrank = "Order", ntaxa = 100,groupmean = "Risk1")
g7 <- t7$plot_bar(bar_full = FALSE, clustering = FALSE, 
                  others_color = "grey70", legend_text_italic = FALSE)+ 
  theme_classic() + 
  theme(axis.title.y = element_text(size = 18),
        axis.text.x = element_text(angle = 30, hjust = 1, size = 8))
g7
ggsave("3.0 Order15_plot_Archaea.png", g7, width = 5, height = 4)
ggsave("3.0 Order15_plot_Archaea.pdf", g7, width = 5, height = 4)
t7 <- trans_abund$new(dataset = Archaea, taxrank = "Phylum", ntaxa = 100,groupmean = "Risk1")
g7 <- t7$plot_bar(bar_full = FALSE, clustering = FALSE, 
                  others_color = "grey70", legend_text_italic = FALSE)+ 
  theme_classic() + 
  theme(axis.title.y = element_text(size = 18),
        axis.text.x = element_text(angle = 30, hjust = 1, size = 8))
g7
ggsave("3.0 Phylum_plot_Archaea.png", g7, width = 12, height = 6)
ggsave("3.0 Phylum_plot_Archaea.pdf", g7, width = 12, height = 6)
#3.Archaea Abundance####
#p Conditons.T
#Fig.4&5 filtered_Archaea1% 0.0000001####
# In this example, the relative abundance threshold is 0.001
# occurrence frequency 0.1; 10% samples should have the target features
filtered_data <- clone(mt)
filtered_data$filter_taxa(rel_abund = 0.0000001, freq = 0.1)
filtered_data$tax_table <- subset(filtered_data$tax_table, Domain == "d__Archaea")
filtered_data
filtered_data$tidy_dataset()
filtered_data$cal_abund()
## return taxa_abund list in the object
class(filtered_data$taxa_abund)
#save the taxa abundance file
filtered_data$save_abund(dirpath = "filtered_Archaea_abund")
#Fig.4a Archaea Phylum level####
# 使用 trans_abund 计算丰度，按Phylum层级、分组求平均
t1 <- trans_abund$new(dataset = filtered_data, taxrank = "Phylum", ntaxa = 10, groupmean = "Risk1")
g7 <- t1$plot_bar(others_color = "grey70", legend_text_italic = FALSE)
g7 + theme_classic() + theme(axis.title.y = element_text(size = 18))
ggsave("3.0 Phylum10_barplot_Archaea.png", g7, width = 3, height = 4)
ggsave("3.0 Phylum10_barplot_Archaea.pdf", g7, width = 3, height = 4)
#Fig.4a donut and radar charts####
t1 <- trans_abund$new(dataset = filtered_data, taxrank = "Phylum", ntaxa = 10, groupmean = "Risk1")
t1$plot_donut(label = FALSE)
g7 <-t1$plot_donut(label = TRUE)
g7
ggsave("3.0 Phylum10_donutplot_Archaea.png", g7, width = 5, height = 4)
ggsave("3.0 Phylum10_donutplot_Archaea.pdf", g7, width = 5, height = 4)
#Fig.5a Archaea Order level####
#Fig.5a donut and radar charts####
t1 <- trans_abund$new(dataset = filtered_data, taxrank = "Order", ntaxa = 10, groupmean = "Risk1")
t1$plot_donut(label = FALSE)
g7 <-t1$plot_donut(label = TRUE)
g7
ggsave("3.0 Order10_donutplot_Archaea.png", g7, width = 5, height = 4)
ggsave("3.0 Order10_donutplot_Archaea.pdf", g7, width = 5, height = 4)
################------Archaea diff-----#####################
#Fig.4b Archaea anova Phylum####
t16<- trans_diff$new(dataset = Archaea, method = "anova", group = "Risk1", 
                     taxa_level = "Phylum", filter_thres = 0.0000001)
#设置排列顺序
t16$group_order <- c("1.Low.risk","2.Moderate.risk","3.High.risk")
# 保存 anova 分析结果为 CSV 文件
write.csv(t16$res_diff, file = "Archaea_anova_result_Phylum.csv", row.names = FALSE)
# 保存丰度表为 CSV 文件
write.csv(t16$res_abund, file = "Archaea_abundance_table_Phylum.csv", row.names = TRUE)
head(t16$res_diff)
head(t16$res_abund)
#Fig.5b Archaea anova Genus####
t16<- trans_diff$new(dataset = Archaea, method = "anova", group = "Risk1", 
                     taxa_level = "Genus", filter_thres = 0.001)
#设置排列顺序
t16$group_order <- c("1.Low.risk","2.Moderate.risk","3.High.risk")
# 保存 anova 分析结果为 CSV 文件
write.csv(t16$res_diff, file = "Archaea_anova_result_Genus.csv", row.names = FALSE)
# 保存丰度表为 CSV 文件
write.csv(t16$res_abund, file = "Archaea_abundance_table_Genus.csv", row.names = TRUE)
head(t16$res_diff)
head(t16$res_abund)
# 合并文件思路有问题
#2.1 Phylum level
#Fig.5b Archaea anova Order####
t16<- trans_diff$new(dataset = Archaea, method = "anova", group = "Risk1", 
                     taxa_level = "Order", filter_thres = 0.005)
#设置排列顺序
t16$group_order <- c("1.Low.risk","2.Moderate.risk","3.High.risk")
# 保存 anova 分析结果为 CSV 文件
write.csv(t16$res_diff, file = "Archaea_anova_result_Order.csv", row.names = FALSE)
# 保存丰度表为 CSV 文件
write.csv(t16$res_abund, file = "Archaea_abundance_table_Order.csv", row.names = TRUE)
head(t16$res_diff)
head(t16$res_abund)
# 合并文件思路有问题
#2.1 Phylum level
#Fig.4b Claude 4 ANOVA Phylum level 分析####
# 读取两个CSV文件
abundance_data <- read.csv("Archaea_abundance_table_Phylum.csv", stringsAsFactors = FALSE)
anova_data <- read.csv("Archaea_anova_result_Phylum.csv", stringsAsFactors = FALSE)
# 查看数据结构
print("Abundance数据结构:")
str(abundance_data)
print("ANOVA数据结构:")
str(anova_data)
# 查看Taxa列的唯一值数量
print(paste("Abundance数据中的唯一Taxa数量:", length(unique(abundance_data$Taxa))))
print(paste("ANOVA数据中的唯一Taxa数量:", length(unique(anova_data$Taxa))))
# 查看每个植物类型的记录数（应该各有57个Phylum）
print("每个植物类型的记录数:")
table(abundance_data$Risk1)
# 注意：abundance数据中植物类型列名是"Risk1"，ANOVA数据中是"Group"
# 需要分别指定两个数据框中对应的列名
merged_data <- merge(abundance_data, anova_data, 
                     by.x = c("Taxa", "Risk1"), 
                     by.y = c("Taxa", "Group"), 
                     all.x = TRUE)  # 左连接，保留abundance数据的所有行
# 设置Plant的因子顺序，与microeco分析中的group_order一致
merged_data$Risk1 <- factor(merged_data$Risk1, levels = c("1.Low.risk","2.Moderate.risk","3.High.risk"))
# 查看合并后的数据结构
print("合并后数据结构:")
str(merged_data)
print(paste("合并后数据行数:", nrow(merged_data)))
print("合并后每个植物类型的记录数:")
table(merged_data$Risk1)
# 验证应该仍然是57个唯一的Phylum
print(paste("合并后唯一Taxa数量:", length(unique(merged_data$Taxa))))
# 查看前几行数据
print("合并后数据前10行:")
head(merged_data, 10)
# 检查是否有缺失的ANOVA结果
missing_anova <- sum(is.na(merged_data$Method))
print(paste("缺失ANOVA结果的记录数:", missing_anova))
# 如果有缺失值，显示缺失的记录
if(missing_anova > 0) {
  print("缺失ANOVA结果的记录:")
  print(merged_data[is.na(merged_data$Method), c("Risk1", "Taxa")])
}
# Sort data: group by Taxa and order Plant within each Taxa as Tree -> Shrub -> Grass
#merged_data <- merged_data[order(merged_data$Risk1, -merged_data$Mean), ]
merged_data <- merged_data[order(merged_data$Taxa, merged_data$Risk1), ]
# 保存合并后的数据
write.csv(merged_data, "Archaea_merged_abundance_anova.csv", row.names = FALSE)
print("合并后的数据已保存为: Archaea_merged_abundance_anova.csv")
# 可选：创建一个更整洁的汇总表，显示每个Taxa在不同Plant下的显著性
# 按照microeco的group_order顺序排列
summary_table <- merged_data[, c("Risk1", "Taxa", "N", "Mean", "SD", "SE", "Letter", "Significance")]
# 创建一个宽格式的表格，便于比较不同植物类型
library(reshape2)
wide_summary <- dcast(summary_table, Taxa ~ Risk1, value.var = "Mean")
wide_letters <- dcast(summary_table, Taxa ~ Risk1, value.var = "Letter")
print("均值的宽格式表格（前10行）:")
head(wide_summary, 10)
print("显著性字母的宽格式表格（前10行）:")
head(wide_letters, 10)
# 保存汇总表
write.csv(summary_table, "Archaea_summary_table.csv", row.names = FALSE)
print("汇总表已保存为: Archaea_summary_table.csv")
#claude4.0 Phylum level sig####
library(dplyr)
library(ggplot2)
library(cowplot)
# 读取数据
merged_df <- read.csv("Archaea_merged_abundance_anova.csv", stringsAsFactors = FALSE)
# 1. 筛选出具有显著性差异的分类单元（Letter列中有不同字母的Taxa）
sig_taxa <- merged_df %>%
  group_by(Taxa) %>%
  summarise(n_letters = n_distinct(Letter), .groups = 'drop') %>%
  filter(n_letters > 1) %>%
  pull(Taxa)
# 2. 提取这些 Taxa 的记录
plot_df <- merged_df %>%
  filter(Taxa %in% sig_taxa) %>%
  # 简化Taxa名称，去掉前缀
  mutate(Taxa_clean = gsub("d__Archaea\\|p__", "", Taxa))
# 3. 计算每个 Taxa 的最大组之间差值和置信区间
diff_df <- plot_df %>%
  group_by(Taxa, Taxa_clean) %>%
  summarise(
    max_mean = max(Mean),
    min_mean = min(Mean),
    diff = max_mean - min_mean,
    se_pooled = sqrt(mean(SE^2)),  # 合并标准误
    ci_low = diff - 1.96 * se_pooled,
    ci_high = diff + 1.96 * se_pooled,
    .groups = 'drop'
  )
# 4. 判断显著性水平（根据字母数量）
sig_level <- merged_df %>%
  filter(Taxa %in% sig_taxa) %>%
  group_by(Taxa) %>%
  summarise(
    n_letters = n_distinct(Letter),
    letters = paste(sort(unique(Letter)), collapse = ""),
    .groups = 'drop'
  ) %>%
  mutate(
    stars = case_when(
      n_letters >= 3 ~ "***",  # 3个或更多不同字母
      n_letters == 2 ~ "**",   # 2个不同字母
      TRUE ~ "*"               # 其他情况
    )
  )
diff_df <- left_join(diff_df, sig_level[, c("Taxa", "stars")], by = "Taxa")
# 5. 设置分类顺序（按差值排序，从大到小）
taxa_order <- diff_df$Taxa_clean[order(diff_df$diff, decreasing = TRUE)]
plot_df$Taxa_clean <- factor(plot_df$Taxa_clean, levels = taxa_order)
diff_df$Taxa_clean <- factor(diff_df$Taxa_clean, levels = taxa_order)
# 6. 创建左侧柱状图（比例图）
p1 <- ggplot(plot_df, aes(x = Mean * 100, y = Taxa_clean, fill = Risk1)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  scale_fill_manual(
    values = c("1.Low.risk" = "#D73027", "2.Moderate.risk" = "#4575B4", "3.High.risk" = "#FDB863"),  
    labels = c("1.Low.risk" = "1.Low.risk", "2.Moderate.risk" = "2.Moderate.risk", "3.High.risk" = "3.High.risk")
  ) +
  scale_x_continuous(
    limits = c(0, max(plot_df$Mean * 100) * 1.02),
    expand = c(0, 0)
  ) +
  labs(x = "Proportions(%)", y = "", fill = "") +
  theme_minimal() +
  theme(
    legend.position = "top",
    legend.direction = "horizontal",
    axis.text.y = element_text(size = 10, face = "italic"),
    axis.text.x = element_text(size = 10),
    axis.title.x = element_text(size = 12),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin = margin(5.5, 5.5, 5.5, 5.5, "pt")
  )
# 7. 创建右侧差异图
p2 <- ggplot(diff_df, aes(x = diff * 100, y = Taxa_clean)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", size = 0.5) +
  geom_errorbarh(aes(xmin = ci_low * 100, xmax = ci_high * 100), 
                 height = 0.3, color = "black", size = 0.5) +
  geom_point(color = "#D73027", size = 2.5) +
  geom_text(aes(x = max(ci_high * 100, na.rm = TRUE) * 1.15, label = stars), 
            hjust = 0, size = 4, fontface = "bold") +
  scale_x_continuous(
    limits = c(min(c(diff_df$ci_low * 100, 0), na.rm = TRUE) * 1.1, 
               max(diff_df$ci_high * 100, na.rm = TRUE) * 1.3),
    expand = c(0, 0)
  ) +
  labs(x = "Difference between proportions(%)", y = "") +
  theme_minimal() +
  theme(
    axis.text.y = element_blank(),
    axis.text.x = element_text(size = 10),
    axis.title.x = element_text(size = 12),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin = margin(5.5, 5.5, 5.5, 5.5, "pt")
  )
# 8. 添加置信区间标签
if(nrow(diff_df) > 0) {
  p2 <- p2 + 
    annotate("text", x = max(diff_df$ci_high * 100, na.rm = TRUE) * 0.6, 
             y = length(taxa_order) + 0.8, 
             label = "95% confidence intervals", 
             size = 3.5, hjust = 0.5)
}
# 9. 组合图表
combined_plot <- plot_grid(
  p1, p2, 
  align = "hv", 
  axis = "tb",
  rel_widths = c(1.2, 1),
  ncol = 2
)
# 10. 添加总标题
title <- ggdraw() + 
  draw_label("B", fontface = "bold", size = 16, hjust = 0) +
  theme(plot.margin = margin(0, 0, 0, 7))

final_plot <- plot_grid(
  title, combined_plot,
  ncol = 1,
  rel_heights = c(0.05, 1)
)
# 显示图表
print(final_plot)
ggsave("3.5 Archaea_sig_Phylum.pdf", final_plot, width = 8, height= 5)
ggsave("3.5 Archaea_sig_Phylum.png", final_plot, width = 8, height= 5)
# 显示筛选出的显著Taxa信息
cat("显著差异的Taxa数量:", length(sig_taxa), "\n")
if(length(sig_taxa) > 0) {
  cat("显著性水平统计:\n")
  print(sig_level[, c("Taxa", "letters", "stars")])
}
#2.1 Fig.4b Archaea Phylum level####
#Species significance Phylum level####
# 读取两个CSV文件
abundance_data <- read.csv("Archaea_abundance_table_Phylum.csv", stringsAsFactors = FALSE)
anova_data <- read.csv("Archaea_anova_result_Phylum.csv", stringsAsFactors = FALSE)
# 查看数据结构
print("Abundance数据结构:")
str(abundance_data)
print("ANOVA数据结构:")
str(anova_data)
# 查看Taxa列的唯一值数量
print(paste("Abundance数据中的唯一Taxa数量:", length(unique(abundance_data$Taxa))))
print(paste("ANOVA数据中的唯一Taxa数量:", length(unique(anova_data$Taxa))))
# 查看每个植物类型的记录数（应该各有57个Phylum）
print("每个植物类型的记录数:")
table(abundance_data$Risk1)
# 注意：abundance数据中植物类型列名是"Risk1"，ANOVA数据中是"Group"
# 需要分别指定两个数据框中对应的列名
merged_data <- merge(abundance_data, anova_data, 
                     by.x = c("Taxa", "Risk1"), 
                     by.y = c("Taxa", "Group"), 
                     all.x = TRUE)  # 左连接，保留abundance数据的所有行
# 设置Plant的因子顺序，与microeco分析中的group_order一致
merged_data$Risk1 <- factor(merged_data$Risk1, levels = c("1.Low.risk","2.Moderate.risk","3.High.risk"))
# 查看合并后的数据结构
print("合并后数据结构:")
str(merged_data)
print(paste("合并后数据行数:", nrow(merged_data)))
print("合并后每个植物类型的记录数:")
table(merged_data$Risk1)
# 验证应该仍然是57个唯一的Phylum
print(paste("合并后唯一Taxa数量:", length(unique(merged_data$Taxa))))
# 查看前几行数据
print("合并后数据前10行:")
head(merged_data, 10)
# 检查是否有缺失的ANOVA结果
missing_anova <- sum(is.na(merged_data$Method))
print(paste("缺失ANOVA结果的记录数:", missing_anova))
# 如果有缺失值，显示缺失的记录
if(missing_anova > 0) {
  print("缺失ANOVA结果的记录:")
  print(merged_data[is.na(merged_data$Method), c("Risk1", "Taxa")])
}
# Sort data: group by Taxa and order Plant within each Taxa as Tree -> Shrub -> Grass
#merged_data <- merged_data[order(merged_data$Risk1, -merged_data$Mean), ]
merged_data <- merged_data[order(merged_data$Taxa, merged_data$Risk1), ]
# 保存合并后的数据
write.csv(merged_data, "Archaea_merged_abundance_anova.csv", row.names = FALSE)
print("合并后的数据已保存为: Archaea_merged_abundance_anova.csv")
# 可选：创建一个更整洁的汇总表，显示每个Taxa在不同Plant下的显著性
# 按照microeco的group_order顺序排列
summary_table <- merged_data[, c("Risk1", "Taxa", "N", "Mean", "SD", "SE", "Letter", "Significance")]
# 创建一个宽格式的表格，便于比较不同植物类型
library(reshape2)
wide_summary <- dcast(summary_table, Taxa ~ Risk1, value.var = "Mean")
wide_letters <- dcast(summary_table, Taxa ~ Risk1, value.var = "Letter")
print("均值的宽格式表格（前10行）:")
head(wide_summary, 10)
print("显著性字母的宽格式表格（前10行）:")
head(wide_letters, 10)
# 保存汇总表
write.csv(summary_table, "Archaea_summary_Phylum_table.csv", row.names = FALSE)
print("汇总表已保存为: Archaea_summary_Phylum_table.csv")
#claude4.0+gpt5 Phylum level sig####
library(dplyr)
library(ggplot2)
library(cowplot)
# 读取数据
merged_df <- read.csv("Archaea_merged_abundance_anova.csv", stringsAsFactors = FALSE)
# 1. 筛选出具有显著性差异的分类单元（Letter列中有不同字母的Taxa）
sig_taxa <- merged_df %>%
  group_by(Taxa) %>%
  summarise(n_letters = n_distinct(Letter), .groups = 'drop') %>%
  filter(n_letters > 1) %>%
  pull(Taxa)
# 2. 提取这些 Taxa 的记录
plot_df <- merged_df %>%
  filter(Taxa %in% sig_taxa) %>%
  mutate(Taxa_clean = gsub("d__Archaea\\|p__", "", Taxa))
# 3. 计算差值和置信区间
diff_df <- plot_df %>%
  group_by(Taxa, Taxa_clean) %>%
  summarise(
    max_mean = max(Mean),
    min_mean = min(Mean),
    diff = max_mean - min_mean,
    se_pooled = sqrt(mean(SE^2)),
    ci_low = diff - 1.96 * se_pooled,
    ci_high = diff + 1.96 * se_pooled,
    .groups = 'drop'
  )
# 4. 判断显著性水平
sig_level <- merged_df %>%
  filter(Taxa %in% sig_taxa) %>%
  group_by(Taxa) %>%
  summarise(
    n_letters = n_distinct(Letter),
    letters = paste(sort(unique(Letter)), collapse = ""),
    .groups = 'drop'
  ) %>%
  mutate(
    stars = case_when(
      n_letters >= 3 ~ "***",
      n_letters == 2 ~ "**",
      TRUE ~ "*"
    )
  )
diff_df <- left_join(diff_df, sig_level[, c("Taxa", "stars")], by = "Taxa")
# 5. 设置分类顺序
taxa_order <- diff_df$Taxa_clean[order(diff_df$diff, decreasing = TRUE)]
plot_df$Taxa_clean <- factor(plot_df$Taxa_clean, levels = taxa_order)
diff_df$Taxa_clean <- factor(diff_df$Taxa_clean, levels = taxa_order)
# 6. 左图
p1 <- ggplot(plot_df, aes(x = Mean * 100, y = Taxa_clean, fill = Risk1)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  # 在柱子上加显著性字母
  geom_text(
    aes(label = Letter),
    position = position_dodge(width = 0.8),
    vjust = -0.3,   # 控制字母与柱子顶端的距离
    size = 9 * 0.35 # 相当于 9号字体
  ) +
  scale_fill_manual(
    values = c("1.Low.risk" = "#D73027", "2.Moderate.risk" = "#4575B4", "3.High.risk" = "#FDB863"),  
    labels = c("1.Low.risk" = "1.Low.risk", "2.Moderate.risk" = "2.Moderate.risk", "3.High.risk" = "3.High.risk")
  ) +
  scale_x_continuous(
    limits = c(0, max(plot_df$Mean * 100) * 1.15),  # 给字母留点空间
    expand = c(0, 0)
  ) +
  labs(x = "Proportions(%)", y = "", fill = "") +
  theme_minimal(base_size = 9) +   # 全局字号设置为 9
  theme(
    legend.position = "top",
    legend.direction = "horizontal",
    axis.text.y = element_text(face = "italic"),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin = margin(5.5, 5.5, 5.5, 5.5, "pt")
  )
# 7. 右图
p2 <- ggplot(diff_df, aes(x = diff * 100, y = Taxa_clean)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", size = 0.5) +
  geom_errorbarh(aes(xmin = ci_low * 100, xmax = ci_high * 100),
                 height = 0.15, color = "black", size = 0.4) +
  geom_point(color = "#D73027", size = 2) +
  geom_text(aes(x = max(ci_high * 100, na.rm = TRUE) * 1.1, label = stars),
            hjust = 0, size = 9 * 0.35, fontface = "bold") +  # 相当于 9 号
  scale_x_continuous(
    limits = c(min(c(diff_df$ci_low * 100, 0), na.rm = TRUE) * 1.1,
               max(diff_df$ci_high * 100, na.rm = TRUE) * 1.25),
    expand = c(0, 0)
  ) +
  labs(x = "Difference between proportions(%)", y = "") +
  theme_minimal(base_size = 9) +
  theme(
    axis.text.y = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin = margin(5.5, 10, 5.5, 5.5, "pt")
  )
# 8. CI 标签
if(nrow(diff_df) > 0) {
  p2 <- p2 +
    annotate("text", x = max(diff_df$ci_high * 100, na.rm = TRUE) * 0.6,
             y = length(taxa_order) + 0.8,
             label = "95% confidence intervals",
             size = 9 * 0.35, hjust = 0.5)
}
# 9. 组合图
combined_plot <- plot_grid(
  p1, p2,
  align = "h",
  rel_widths = c(2.5, 1),
  ncol = 2
)
# 10. 标题
title <- ggdraw() +
  draw_label("B", fontface = "bold", size = 9, hjust = 0) +
  theme(plot.margin = margin(0, 0, 0, 7))
final_plot <- plot_grid(
  title, combined_plot,
  ncol = 1,
  rel_heights = c(0.05, 1)
)
# 保存
print(final_plot)
ggsave("3.5 Archaea_sig_Phylum.pdf", final_plot, width = 4, height = 5)
ggsave("3.5 Archaea_sig_Phylum.png", final_plot, width = 4, height = 5)
# 显著Taxa统计
cat("显著差异的Taxa数量:", length(sig_taxa), "\n")
if(length(sig_taxa) > 0) {
  cat("显著性水平统计:\n")
  print(sig_level[, c("Taxa", "letters", "stars")])
}
#2.2 Genus level####
#Species significance Genus level####
# 读取两个CSV文件
abundance_data <- read.csv("Archaea_abundance_table_Genus.csv", stringsAsFactors = FALSE)
anova_data <- read.csv("Archaea_anova_result_Genus.csv", stringsAsFactors = FALSE)
# 查看数据结构
print("Abundance数据结构:")
str(abundance_data)
print("ANOVA数据结构:")
str(anova_data)
# 查看Taxa列的唯一值数量
print(paste("Abundance数据中的唯一Taxa数量:", length(unique(abundance_data$Taxa))))
print(paste("ANOVA数据中的唯一Taxa数量:", length(unique(anova_data$Taxa))))
# 查看每个植物类型的记录数（应该各有57个Genus）
print("每个植物类型的记录数:")
table(abundance_data$Risk1)
# 注意：abundance数据中植物类型列名是"Risk1"，ANOVA数据中是"Group"
# 需要分别指定两个数据框中对应的列名
merged_data <- merge(abundance_data, anova_data, 
                     by.x = c("Taxa", "Risk1"), 
                     by.y = c("Taxa", "Group"), 
                     all.x = TRUE)  # 左连接，保留abundance数据的所有行
# 设置Plant的因子顺序，与microeco分析中的group_order一致
merged_data$Risk1 <- factor(merged_data$Risk1, levels = c("1.Low.risk","2.Moderate.risk","3.High.risk"))
# 查看合并后的数据结构
print("合并后数据结构:")
str(merged_data)
print(paste("合并后数据行数:", nrow(merged_data)))
print("合并后每个植物类型的记录数:")
table(merged_data$Risk1)
# 验证应该仍然是57个唯一的Genus
print(paste("合并后唯一Taxa数量:", length(unique(merged_data$Taxa))))
# 查看前几行数据
print("合并后数据前10行:")
head(merged_data, 10)
# 检查是否有缺失的ANOVA结果
missing_anova <- sum(is.na(merged_data$Method))
print(paste("缺失ANOVA结果的记录数:", missing_anova))
# 如果有缺失值，显示缺失的记录
if(missing_anova > 0) {
  print("缺失ANOVA结果的记录:")
  print(merged_data[is.na(merged_data$Method), c("Risk1", "Taxa")])
}
# Sort data: group by Taxa and order Plant within each Taxa as Tree -> Shrub -> Grass
#merged_data <- merged_data[order(merged_data$Risk1, -merged_data$Mean), ]
merged_data <- merged_data[order(merged_data$Taxa, merged_data$Risk1), ]
# 保存合并后的数据
write.csv(merged_data, "Archaea_merged_abundance_anova.csv", row.names = FALSE)
print("合并后的数据已保存为: Archaea_merged_abundance_anova.csv")
# 可选：创建一个更整洁的汇总表，显示每个Taxa在不同Plant下的显著性
# 按照microeco的group_order顺序排列
summary_table <- merged_data[, c("Risk1", "Taxa", "N", "Mean", "SD", "SE", "Letter", "Significance")]
# 创建一个宽格式的表格，便于比较不同植物类型
library(reshape2)
wide_summary <- dcast(summary_table, Taxa ~ Risk1, value.var = "Mean")
wide_letters <- dcast(summary_table, Taxa ~ Risk1, value.var = "Letter")
print("均值的宽格式表格（前10行）:")
head(wide_summary, 10)
print("显著性字母的宽格式表格（前10行）:")
head(wide_letters, 10)
# 保存汇总表
write.csv(summary_table, "Archaea_summary_Genus_table.csv", row.names = FALSE)
print("汇总表已保存为: Archaea_summary_Genus_table.csv")
#claude4.0+gpt5 Genus level sig####
library(dplyr)
library(ggplot2)
library(cowplot)
# 读取数据
merged_df <- read.csv("Archaea_merged_abundance_anova.csv", stringsAsFactors = FALSE)
# 1. 筛选出具有显著性差异的分类单元（Letter列中有不同字母的Taxa）
sig_taxa <- merged_df %>%
  group_by(Taxa) %>%
  summarise(n_letters = n_distinct(Letter), .groups = 'drop') %>%
  filter(n_letters > 1) %>%
  pull(Taxa)
# 2. 提取这些 Taxa 的记录
plot_df <- merged_df %>%
  filter(Taxa %in% sig_taxa) %>%
  mutate(Taxa_clean = gsub("d__Archaea\\|p__", "", Taxa))
# 3. 计算差值和置信区间
diff_df <- plot_df %>%
  group_by(Taxa, Taxa_clean) %>%
  summarise(
    max_mean = max(Mean),
    min_mean = min(Mean),
    diff = max_mean - min_mean,
    se_pooled = sqrt(mean(SE^2)),
    ci_low = diff - 1.96 * se_pooled,
    ci_high = diff + 1.96 * se_pooled,
    .groups = 'drop'
  )
# 4. 判断显著性水平
sig_level <- merged_df %>%
  filter(Taxa %in% sig_taxa) %>%
  group_by(Taxa) %>%
  summarise(
    n_letters = n_distinct(Letter),
    letters = paste(sort(unique(Letter)), collapse = ""),
    .groups = 'drop'
  ) %>%
  mutate(
    stars = case_when(
      n_letters >= 3 ~ "***",
      n_letters == 2 ~ "**",
      TRUE ~ "*"
    )
  )
diff_df <- left_join(diff_df, sig_level[, c("Taxa", "stars")], by = "Taxa")
# 5. 设置分类顺序
taxa_order <- diff_df$Taxa_clean[order(diff_df$diff, decreasing = TRUE)]
plot_df$Taxa_clean <- factor(plot_df$Taxa_clean, levels = taxa_order)
diff_df$Taxa_clean <- factor(diff_df$Taxa_clean, levels = taxa_order)
# 6. 左图
p1 <- ggplot(plot_df, aes(x = Mean * 100, y = Taxa_clean, fill = Risk1)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  # 在柱子上加显著性字母
  geom_text(
    aes(label = Letter),
    position = position_dodge(width = 0.8),
    vjust = -0.3,   # 控制字母与柱子顶端的距离
    size = 9 * 0.35 # 相当于 9号字体
  ) +
  scale_fill_manual(
    values = c("1.Low.risk" = "#D73027", "2.Moderate.risk" = "#4575B4", "3.High.risk" = "#FDB863"),  
    labels = c("1.Low.risk" = "1.Low.risk", "2.Moderate.risk" = "2.Moderate.risk", "3.High.risk" = "3.High.risk")
  ) +
  scale_x_continuous(
    limits = c(0, max(plot_df$Mean * 100) * 1.15),  # 给字母留点空间
    expand = c(0, 0)
  ) +
  labs(x = "Proportions(%)", y = "", fill = "") +
  theme_minimal(base_size = 9) +   # 全局字号设置为 9
  theme(
    legend.position = "top",
    legend.direction = "horizontal",
    axis.text.y = element_text(face = "italic"),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin = margin(5.5, 5.5, 5.5, 5.5, "pt")
  )
# 7. 右图
p2 <- ggplot(diff_df, aes(x = diff * 100, y = Taxa_clean)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", size = 0.5) +
  geom_errorbarh(aes(xmin = ci_low * 100, xmax = ci_high * 100),
                 height = 0.15, color = "black", size = 0.4) +
  geom_point(color = "#D73027", size = 2) +
  geom_text(aes(x = max(ci_high * 100, na.rm = TRUE) * 1.1, label = stars),
            hjust = 0, size = 9 * 0.35, fontface = "bold") +  # 相当于 9 号
  scale_x_continuous(
    limits = c(min(c(diff_df$ci_low * 100, 0), na.rm = TRUE) * 1.1,
               max(diff_df$ci_high * 100, na.rm = TRUE) * 1.25),
    expand = c(0, 0)
  ) +
  labs(x = "Difference between proportions(%)", y = "") +
  theme_minimal(base_size = 9) +
  theme(
    axis.text.y = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin = margin(5.5, 10, 5.5, 5.5, "pt")
  )
# 8. CI 标签
if(nrow(diff_df) > 0) {
  p2 <- p2 +
    annotate("text", x = max(diff_df$ci_high * 100, na.rm = TRUE) * 0.6,
             y = length(taxa_order) + 0.8,
             label = "95% confidence intervals",
             size = 9 * 0.35, hjust = 0.5)
}
# 9. 组合图
combined_plot <- plot_grid(
  p1, p2,
  align = "h",
  rel_widths = c(2.5, 1),
  ncol = 2
)
# 10. 标题
title <- ggdraw() +
  draw_label("B", fontface = "bold", size = 9, hjust = 0) +
  theme(plot.margin = margin(0, 0, 0, 7))

final_plot <- plot_grid(
  title, combined_plot,
  ncol = 1,
  rel_heights = c(0.05, 1)
)
# 保存
print(final_plot)
ggsave("3.5 Archaea_sig_Genus.pdf", final_plot, width = 4, height = 5)
ggsave("3.5 Archaea_sig_Genus.png", final_plot, width = 4, height = 5)
# 显著Taxa统计
cat("显著差异的Taxa数量:", length(sig_taxa), "\n")
if(length(sig_taxa) > 0) {
  cat("显著性水平统计:\n")
  print(sig_level[, c("Taxa", "letters", "stars")])
}
#2.3 Fig.5b Archaea Order level####
#Species significance Order level####
# 读取两个CSV文件
abundance_data <- read.csv("Archaea_abundance_table_Order.csv", stringsAsFactors = FALSE)
anova_data <- read.csv("Archaea_anova_result_Order.csv", stringsAsFactors = FALSE)
# 查看数据结构
print("Abundance数据结构:")
str(abundance_data)
print("ANOVA数据结构:")
str(anova_data)
# 查看Taxa列的唯一值数量
print(paste("Abundance数据中的唯一Taxa数量:", length(unique(abundance_data$Taxa))))
print(paste("ANOVA数据中的唯一Taxa数量:", length(unique(anova_data$Taxa))))
# 查看每个植物类型的记录数（应该各有57个Order）
print("每个植物类型的记录数:")
table(abundance_data$Risk1)
# 注意：abundance数据中植物类型列名是"Risk1"，ANOVA数据中是"Group"
# 需要分别指定两个数据框中对应的列名
merged_data <- merge(abundance_data, anova_data, 
                     by.x = c("Taxa", "Risk1"), 
                     by.y = c("Taxa", "Group"), 
                     all.x = TRUE)  # 左连接，保留abundance数据的所有行
# 设置Plant的因子顺序，与microeco分析中的group_order一致
merged_data$Risk1 <- factor(merged_data$Risk1, levels = c("1.Low.risk","2.Moderate.risk","3.High.risk"))
# 查看合并后的数据结构
print("合并后数据结构:")
str(merged_data)
print(paste("合并后数据行数:", nrow(merged_data)))
print("合并后每个植物类型的记录数:")
table(merged_data$Risk1)
# 验证应该仍然是57个唯一的Order
print(paste("合并后唯一Taxa数量:", length(unique(merged_data$Taxa))))
# 查看前几行数据
print("合并后数据前10行:")
head(merged_data, 10)
# 检查是否有缺失的ANOVA结果
missing_anova <- sum(is.na(merged_data$Method))
print(paste("缺失ANOVA结果的记录数:", missing_anova))
# 如果有缺失值，显示缺失的记录
if(missing_anova > 0) {
  print("缺失ANOVA结果的记录:")
  print(merged_data[is.na(merged_data$Method), c("Risk1", "Taxa")])
}
# Sort data: group by Taxa and order Plant within each Taxa as Tree -> Shrub -> Grass
#merged_data <- merged_data[order(merged_data$Risk1, -merged_data$Mean), ]
merged_data <- merged_data[order(merged_data$Taxa, merged_data$Risk1), ]
# 保存合并后的数据
write.csv(merged_data, "Archaea_merged_abundance_anova.csv", row.names = FALSE)
print("合并后的数据已保存为: Archaea_merged_abundance_anova.csv")
# 可选：创建一个更整洁的汇总表，显示每个Taxa在不同Plant下的显著性
# 按照microeco的group_order顺序排列
summary_table <- merged_data[, c("Risk1", "Taxa", "N", "Mean", "SD", "SE", "Letter", "Significance")]
# 创建一个宽格式的表格，便于比较不同植物类型
library(reshape2)
wide_summary <- dcast(summary_table, Taxa ~ Risk1, value.var = "Mean")
wide_letters <- dcast(summary_table, Taxa ~ Risk1, value.var = "Letter")
print("均值的宽格式表格（前10行）:")
head(wide_summary, 10)
print("显著性字母的宽格式表格（前10行）:")
head(wide_letters, 10)
# 保存汇总表
write.csv(summary_table, "Archaea_summary_Order_table.csv", row.names = FALSE)
print("汇总表已保存为: Archaea_summary_Order_table.csv")
#claude4.0+gpt5 Order level sig####
library(dplyr)
library(ggplot2)
library(cowplot)
# 读取数据
merged_df <- read.csv("Archaea_merged_abundance_anova.csv", stringsAsFactors = FALSE)
# 1. 筛选出具有显著性差异的分类单元（Letter列中有不同字母的Taxa）
sig_taxa <- merged_df %>%
  group_by(Taxa) %>%
  summarise(n_letters = n_distinct(Letter), .groups = 'drop') %>%
  filter(n_letters > 1) %>%
  pull(Taxa)
# 2. 提取这些 Taxa 的记录
plot_df <- merged_df %>%
  filter(Taxa %in% sig_taxa) %>%
  mutate(Taxa_clean = gsub("d__Archaea\\|p__", "", Taxa))
# 3. 计算差值和置信区间
diff_df <- plot_df %>%
  group_by(Taxa, Taxa_clean) %>%
  summarise(
    max_mean = max(Mean),
    min_mean = min(Mean),
    diff = max_mean - min_mean,
    se_pooled = sqrt(mean(SE^2)),
    ci_low = diff - 1.96 * se_pooled,
    ci_high = diff + 1.96 * se_pooled,
    .groups = 'drop'
  )
# 4. 判断显著性水平
sig_level <- merged_df %>%
  filter(Taxa %in% sig_taxa) %>%
  group_by(Taxa) %>%
  summarise(
    n_letters = n_distinct(Letter),
    letters = paste(sort(unique(Letter)), collapse = ""),
    .groups = 'drop'
  ) %>%
  mutate(
    stars = case_when(
      n_letters >= 3 ~ "***",
      n_letters == 2 ~ "**",
      TRUE ~ "*"
    )
  )
diff_df <- left_join(diff_df, sig_level[, c("Taxa", "stars")], by = "Taxa")
# 5. 设置分类顺序
taxa_order <- diff_df$Taxa_clean[order(diff_df$diff, decreasing = TRUE)]
plot_df$Taxa_clean <- factor(plot_df$Taxa_clean, levels = taxa_order)
diff_df$Taxa_clean <- factor(diff_df$Taxa_clean, levels = taxa_order)
# 6. 左图
p1 <- ggplot(plot_df, aes(x = Mean * 100, y = Taxa_clean, fill = Risk1)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  # 在柱子上加显著性字母
  geom_text(
    aes(label = Letter),
    position = position_dodge(width = 0.8),
    vjust = -0.3,   # 控制字母与柱子顶端的距离
    size = 9 * 0.35 # 相当于 9号字体
  ) +
  scale_fill_manual(
    values = c("1.Low.risk" = "#D73027", "2.Moderate.risk" = "#4575B4", "3.High.risk" = "#FDB863"),  
    labels = c("1.Low.risk" = "1.Low.risk", "2.Moderate.risk" = "2.Moderate.risk", "3.High.risk" = "3.High.risk")
  ) +
  scale_x_continuous(
    limits = c(0, max(plot_df$Mean * 100) * 1.15),  # 给字母留点空间
    expand = c(0, 0)
  ) +
  labs(x = "Proportions(%)", y = "", fill = "") +
  theme_minimal(base_size = 9) +   # 全局字号设置为 9
  theme(
    legend.position = "top",
    legend.direction = "horizontal",
    axis.text.y = element_text(face = "italic"),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin = margin(5.5, 5.5, 5.5, 5.5, "pt")
  )
# 7. 右图
p2 <- ggplot(diff_df, aes(x = diff * 100, y = Taxa_clean)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", size = 0.5) +
  geom_errorbarh(aes(xmin = ci_low * 100, xmax = ci_high * 100),
                 height = 0.15, color = "black", size = 0.4) +
  geom_point(color = "#D73027", size = 2) +
  geom_text(aes(x = max(ci_high * 100, na.rm = TRUE) * 1.1, label = stars),
            hjust = 0, size = 9 * 0.35, fontface = "bold") +  # 相当于 9 号
  scale_x_continuous(
    limits = c(min(c(diff_df$ci_low * 100, 0), na.rm = TRUE) * 1.1,
               max(diff_df$ci_high * 100, na.rm = TRUE) * 1.25),
    expand = c(0, 0)
  ) +
  labs(x = "Difference between proportions(%)", y = "") +
  theme_minimal(base_size = 9) +
  theme(
    axis.text.y = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin = margin(5.5, 10, 5.5, 5.5, "pt")
  )
# 8. CI 标签
if(nrow(diff_df) > 0) {
  p2 <- p2 +
    annotate("text", x = max(diff_df$ci_high * 100, na.rm = TRUE) * 0.6,
             y = length(taxa_order) + 0.8,
             label = "95% confidence intervals",
             size = 9 * 0.35, hjust = 0.5)
}
# 9. 组合图
combined_plot <- plot_grid(
  p1, p2,
  align = "h",
  rel_widths = c(2.5, 1),
  ncol = 2
)
# 10. 标题
title <- ggdraw() +
  draw_label("B", fontface = "bold", size = 9, hjust = 0) +
  theme(plot.margin = margin(0, 0, 0, 7))

final_plot <- plot_grid(
  title, combined_plot,
  ncol = 1,
  rel_heights = c(0.05, 1)
)
# 保存
print(final_plot)
ggsave("3.5 Archaea_sig_Order.pdf", final_plot, width = 8, height = 5)
ggsave("3.5 Archaea_sig_Order.png", final_plot, width = 8, height = 5)
# 显著Taxa统计
cat("显著差异的Taxa数量:", length(sig_taxa), "\n")
if(length(sig_taxa) > 0) {
  cat("显著性水平统计:\n")
  print(sig_level[, c("Taxa", "letters", "stars")])
}
#Fig.6a&b&c Archaea ancombc2批量进行两两比较全部注释####
# 1. Load necessary libraries
library(microeco)
library(ggplot2)
library(ggrepel)

# 2. Prepare the dataset for analysis
# Clone the original dataset object (assuming 'mt' is your microtable object)
Archaea <- clone(mt)
# Filter the taxa table to include only Archaea
Archaea$tax_table <- subset(Archaea$tax_table, Domain == "d__Archaea")
# Tidy the dataset after filtering
Archaea$tidy_dataset()
mt_sub <- Archaea$clone()

# Define the three pairwise comparisons
comparisons <- list(
  c("1.Low.risk", "3.High.risk"),
  c("1.Low.risk", "2.Moderate.risk"),
  c("2.Moderate.risk", "3.High.risk")
)

# Initialize a list to store the ANCOM-BC2 results
t_results <- list()

# 3. Perform pairwise differential abundance analysis using a loop
for (comp in comparisons) {
  # Create a temporary subset for the current comparison
  mt_temp <- mt_sub$clone()
  mt_temp$sample_table <- mt_temp$sample_table[mt_temp$sample_table$Risk1 %in% comp, ]
  mt_temp$otu_table <- mt_temp$otu_table[, rownames(mt_temp$sample_table)]
  
  # Run ANCOM-BC2 on the subsetted data
  t_result <- trans_diff$new(
    dataset = mt_temp,
    method = "ancombc2",
    group = "Risk1",
    taxa_level = "Genus",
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
  res$Significance[res$P.adj < padj_thresh & res$lfc > lfc_thresh] <- down_label  # sign fix 20261230: CSAI lfc > 0 = other (right, non-reference) group
  res$Significance[res$P.adj < padj_thresh & res$lfc < -lfc_thresh] <- up_label  # sign fix 20261230: CSAI lfc < 0 = base (left, reference) group
  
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
  filename <- paste0("Archaea_", output_prefix, "_", base, "_vs_", other)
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
#Fig.6a&b&c Archaea ancombc2批量只显示上调和下调各自前 5 个显著差异的分类单元（按 log2FC 的绝对值排序）#####
#标签显示到 Genus 水平，如果没有 Genus，则自动往上回溯到 Family → Order → Class → Phylum
# 1. Load necessary libraries
library(microeco)
library(ggplot2)
library(ggrepel)
# 2. Prepare the dataset for analysis
# Clone the original dataset object (assuming 'mt' is your microtable object)
Archaea <- clone(mt)
# Filter the taxa table to include only Archaea
Archaea$tax_table <- subset(Archaea$tax_table, Domain == "d__Archaea")
# Tidy the dataset after filtering
Archaea$tidy_dataset()
mt_sub <- Archaea$clone()

# Define the three pairwise comparisons
comparisons <- list(
  c("1.Low.risk", "3.High.risk"),
  c("1.Low.risk", "2.Moderate.risk"),
  c("2.Moderate.risk", "3.High.risk")
)

# Initialize a list to store the ANCOM-BC2 results
t_results <- list()

# 3. Perform pairwise differential abundance analysis using a loop
for (comp in comparisons) {
  # Create a temporary subset for the current comparison
  mt_temp <- mt_sub$clone()
  mt_temp$sample_table <- mt_temp$sample_table[mt_temp$sample_table$Risk1 %in% comp, ]
  mt_temp$otu_table <- mt_temp$otu_table[, rownames(mt_temp$sample_table)]
  
  # Run ANCOM-BC2 on the subsetted data
  t_result <- trans_diff$new(
    dataset = mt_temp,
    method = "ancombc2",
    group = "Risk1",
    taxa_level = "Genus",
    filter_thres = 0.0000001
  )
  
  # Store the results with a clear name (e.g., "Tree_vs_Shrub")
  t_results[[paste(comp[1], comp[2], sep = "_vs_")]] <- t_result
}

# 4. Define a custom function to generate and save volcano plots
plot_volcano_label <- function(trans_diff_obj, base, other, 
                               padj_thresh = 0.05, lfc_thresh = 0.3,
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
  
  # Calculate -log10(FDR)
  res$negLogP <- -log10(res$P.adj + 1e-10)
  
  # Define labels
  up_label <- paste("Upregulated (", base, ">", other, ")", sep = "")
  down_label <- paste("Downregulated (", base, "<", other, ")", sep = "")
  ns_label <- "Not significant"
  
  # Assign categories
  res$Significance <- ns_label
  res$Significance[res$P.adj < padj_thresh & res$lfc > lfc_thresh] <- down_label  # sign fix 20261230: CSAI lfc > 0 = other (right, non-reference) group
  res$Significance[res$P.adj < padj_thresh & res$lfc < -lfc_thresh] <- up_label  # sign fix 20261230: CSAI lfc < 0 = base (left, reference) group
  
  # Count numbers
  up_count <- sum(res$Significance == up_label, na.rm = TRUE)
  down_count <- sum(res$Significance == down_label, na.rm = TRUE)
  total_count <- nrow(res)
  
  # --- 只显示上调和下调各自前5个 ---
  res$label <- ""
  sig_res <- res[res$Significance != ns_label, ]
  if (nrow(sig_res) > 0) {
    # Upregulated
    up_sig <- sig_res[sig_res$Significance == up_label, ]
    up_sig <- up_sig[order(abs(up_sig$lfc), decreasing = TRUE), ]
    top_up <- head(up_sig, 5)
    
    # Downregulated
    down_sig <- sig_res[sig_res$Significance == down_label, ]
    down_sig <- down_sig[order(abs(down_sig$lfc), decreasing = TRUE), ]
    top_down <- head(down_sig, 5)
    
    # Combine
    top_taxa <- rbind(top_up, top_down)
    res$label[match(top_taxa$Taxa, res$Taxa)] <- top_taxa$Taxa
  }
  # --------------------------------
  
  # Colors & shapes
  shape_values <- c(24, 21, 25) # Up-tri, circle, down-tri
  fill_values <- c("#FF4500", "grey", "#1E90FF")
  color_values <- c("#FF4500", "grey20", "#1E90FF")
  names(shape_values) <- names(fill_values) <- names(color_values) <- c(up_label, ns_label, down_label)
  
  # Plot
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
  
  # Save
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

# 6. Combine picture
library(patchwork) # 用来拼图
# Generate and save the volcano plots for all three comparisons
plot_list <- list()
for (comp in names(t_results)) {
  comparison <- strsplit(comp, "_vs_")[[1]]
  base <- comparison[1]
  other <- comparison[2]
  p <- plot_volcano_label(
    t_results[[comp]], base, other, 
    padj_thresh = 0.05, lfc_thresh = 0.3, 
    output_prefix = "volcano"
  ) +
    theme(legend.position = "bottom") # legend 移到底部
  plot_list[[comp]] <- p
}
# 确保顺序：Low vs High, Low vs Moderate, Moderate vs High
order_comp <- c(
  "1.Low.risk_vs_2.Moderate.risk", 
  "1.Low.risk_vs_3.High.risk", 
  "2.Moderate.risk_vs_3.High.risk")
plot_list <- plot_list[order_comp]
# 用 patchwork 横向排列
combined_plot <- plot_list[[1]] + plot_list[[2]] + plot_list[[3]] +
  plot_layout(ncol = 3, guides = "collect") &
  theme(legend.position = "bottom")
# 保存合并大图
ggsave("Archaea_volcano_combined.png", plot = combined_plot, 
       width = 8, height = 4.5, dpi = 300)
ggsave("Archaea_volcano_combined.pdf", plot = combined_plot, 
       width = 8, height = 4.5)