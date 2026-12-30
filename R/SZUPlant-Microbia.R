library(tidyverse)
library(magrittr)
library(ggplot2)
library(microeco)#citation("microeco") ?microeco ?microtable
library(pheatmap)
##########################################################
#########-------Green Space Plant type----------##########
##########################################################
# 设置工作路径 
# Plant 路径位置####
setwd("D:/paper/PHD/20250114szuplantmicrobia/1.Table")
getwd()
# 载入数据####
otu <- read.csv("otu.csv", row.names = 1)       # 所有OTU表格
group <- read.csv("group.csv", row.names = 1)   # 样本信息表
tax <- read.csv("tax.csv", row.names = 1)       # 分类注释表
# print group
print(head(otu))
print(head(tax))
print(head(group))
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
t1 <- trans_abund$new(dataset = mt, taxrank = "Domain", ntaxa = 8, groupmean = "Plant")
# Require ggalluvial package
library(ggalluvial)
# Plot with x-axis (Plant) ordered from smallest to largest
t1 <- trans_abund$new(dataset = mt, taxrank = "Domain", ntaxa = 15, groupmean = "Plant")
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
unique(mt$sample_table$Plant)
t1 <- trans_abund$new(dataset = mt, taxrank = "Phylum", ntaxa = 15, groupmean = "Plant")
g1 <- t1$plot_bar(others_color = "grey70", legend_text_italic = FALSE, coord_flip = F,clustering = F)+ 
  theme_classic() + 
  theme(axis.title.y = element_text(size = 18),
        axis.text.x = element_text(angle = 30, hjust = 1, size = 11))
g1
ggsave("0.0 abundance_Phylum_15.pdf", g1, width = 16, height = 10)
ggsave("0.0 abundance_Phylum_15.png", g1, width = 16, height = 10) 
t1 <- trans_abund$new(dataset = mt, taxrank = "Phylum", ntaxa = 15)
# require package ggh4x, first run install.packages("ggh4x") if not installed
g1 <- t1$plot_bar(others_color = "grey70", facet ="Plant", xtext_keep = FALSE, legend_text_italic = FALSE, barwidth = 1)+ 
  theme_classic() + 
  theme(axis.title.y = element_text(size = 18),
        axis.text.x = element_text(angle = 30, hjust = 1, size = 5))
g1
ggsave("0.0 abundance_Phylum_Type.pdf", g1, width = 16, height = 10)
ggsave("0.0 abundance_Phylum_Type.png", g1, width = 16, height = 10) 
t1 <- trans_abund$new(dataset = mt, taxrank = "Domain", ntaxa = 15)
# require package ggh4x, first run install.packages("ggh4x") if not installed
g1 <- t1$plot_bar(others_color = "grey70", facet = "Plant", xtext_keep = FALSE, legend_text_italic = FALSE, barwidth = 1)+ 
  theme_classic() + 
  theme(axis.title.y = element_text(size = 18),
        axis.text.x = element_text(angle = 30, hjust = 1, size = 5))
g1
ggsave("0.0f abundance_Domain_Type.pdf", g1, width = 16, height = 10)
ggsave("0.0f abundance_Domain_Type.png", g1, width = 16, height = 10) 
##########################################################
##########################################################
################-------Result1----------##################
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
tmp <- Bacteria$merge_samples("Plant")
t13 <- trans_venn$new(tmp, ratio = "seqratio")
g9<-t13$plot_venn()
g9
ggsave("2.venn_groupBacteria.pdf", g9, width = 16, height = 10)
ggsave("2.venn_groupBacteria.png", g9, width = 16, height = 10)
#2.Bacteria a diversity####
t14 <- trans_alpha$new(dataset = Bacteria, group = "Plant")
t14$cal_diff(method = "anova", formula = "Plant")
head(t14$res_diff)
t14$cal_diff(method = "wilcox")
t14$cal_diff(method = "anova")
p1<-t14$plot_alpha(measure = "Chao1", shape = "Plant", add = "jitter", y_start = 0.1, y_increase = 0.1)
p2<-t14$plot_alpha(measure = "ACE", shape = "Plant", add = "jitter", y_start = 0.1, y_increase = 0.1)
p3<-t14$plot_alpha(measure = "Shannon", shape = "Plant", add = "jitter", y_start = 0.1, y_increase = 0.1)
p4<-t14$plot_alpha(measure = "Simpson", shape = "Plant", add = "jitter", y_start = 0.1, y_increase = 0.1)
combined_plot <- ggarrange(p1, p2, p3, p4, 
                           labels = c("A", "B", "C", "D"), # ????????????
                           ncol = 2, nrow = 2) # ??????????????????
combined_plot
ggsave("2.1 a_diversity_groupBacteria.pdf", combined_plot, width = 16, height = 10)
ggsave("2.1 a_diversity_groupBacteria.png", combined_plot, width = 16, height = 10)
#2.PCoA b diversity####
library(microeco)
library(magrittr)
library(ggplot2)
library(aplot)
# Clone dataset and perform PCoA
dataset <- clone(Bacteria)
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
ggsave("2.2 β_diversity_PCoA_Bacteria.pdf", g1, width = 5, height= 4)
ggsave("2.2 β_diversity_PCoA_Bacteria.png", g1, width = 5, height= 4)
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
ggsave("2.3 β_diversity_box_Bacteria.pdf", g2, width = 5, height= 4)
ggsave("2.3 β_diversity_box_Bacteria.png", g2, width = 5, height= 4)
tmp <- clone(Bacteria)
tmp$sample_table %<>% subset(Plant%in% c("Grass","Shrub","Tree"))
tmp$tidy_dataset()
t1 <- trans_beta$new(dataset = tmp, group = "Plant")
g10 <- t1$plot_clustering(group = "Plant", replace_name = c("Plant")) 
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
t1 <- trans_abund$new(dataset = filtered_data, taxrank = "Phylum", ntaxa = 10, groupmean = "Plant")
g7 <- t1$plot_bar(others_color = "grey70", legend_text_italic = FALSE)
g7 + theme_classic() + theme(axis.title.y = element_text(size = 18))
ggsave("2.0 Phylum10_barplot_Bacteria.png", g7, width = 3, height = 4)
ggsave("2.0 Phylum10_barplot_Bacteria.pdf", g7, width = 3, height = 4)
#Fig.4a donut and radar charts####
t1 <- trans_abund$new(dataset = filtered_data, taxrank = "Phylum", ntaxa = 10, groupmean = "Plant")
t1$plot_donut(label = FALSE)
g7 <-t1$plot_donut(label = TRUE)
g7
ggsave("2.0 Phylum10_donutplot_Bacteria.png", g7, width = 5, height = 4)
ggsave("2.0 Phylum10_donutplot_Bacteria.pdf", g7, width = 5, height = 4)
#Fig.5a Bacteria Order level####
#Fig.5a donut and radar charts####
t1 <- trans_abund$new(dataset = filtered_data, taxrank = "Order", ntaxa = 10, groupmean = "Plant")
t1$plot_donut(label = FALSE)
g7 <-t1$plot_donut(label = TRUE)
g7
ggsave("2.0 Order10_donutplot_Bacteria.png", g7, width = 5, height = 4)
ggsave("2.0 Order10_donutplot_Bacteria.pdf", g7, width = 5, height = 4)
###############-------Bacteria diff------###############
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
# ==========================================================================
# Bacteria Phylum 显著性分析与可视化完整流程
# ==========================================================================
#Fig.4b Bacteria anova Phylum####
library(dplyr)
library(ggplot2)
library(cowplot)
library(reshape2)

# 1. 数据提取与核心合并 (解决列名不匹配问题) -----------------------------------
t16<- trans_diff$new(dataset = filtered_data, method = "anova", group = "Plant", 
                     taxa_level = "Phylum", filter_thres = 0.0000001)

df_abund <- t16$res_abund
df_diff <- t16$res_diff
#设置排列顺序
group_order <- c("Tree", "Shrub", "Grass")

# 自动统一分组列名：如果 df_abund 里的列名是 "Plant"，统一改为 "Group"
if ("Plant" %in% colnames(df_abund)) {
  df_abund <- df_abund %>% rename(Group = Plant)
}

# 双键精确合并 (Taxa + Group)
merged_df <- df_abund %>%
  left_join(df_diff %>% select(Taxa, Group, Letter, Significance), 
            by = c("Taxa", "Group")) %>%
  mutate(Plant = factor(Group, levels = group_order))

# 2. 筛选具有显著差异的 Phylum -----------------------------------------------
# 规则：在不同植物类型间，字母标注不完全一致的物种
sig_taxa <- merged_df %>%
  group_by(Taxa) %>%
  summarise(n_letters = n_distinct(Letter), .groups = 'drop') %>%
  filter(n_letters > 1) %>%
  pull(Taxa)

# 准备绘图数据
plot_df <- merged_df %>%
  filter(Taxa %in% sig_taxa) %>%
  # 清理分类名称，仅保留属名
  mutate(Taxa_clean = gsub(".*p__", "", Taxa)) %>%
  mutate(Taxa_clean = ifelse(Taxa_clean == "" | is.na(Taxa_clean), "Unclassified", Taxa_clean))

# 3. 计算差异 (Max-Min) 与置信区间 -------------------------------------------
diff_df <- plot_df %>%
  group_by(Taxa, Taxa_clean) %>%
  summarise(
    max_mean = max(Mean),
    min_mean = min(Mean),
    diff = (max_mean - min_mean) * 100,  # 转换为百分比
    se_pooled = sqrt(mean(SE^2, na.rm = TRUE)) * 100,
    .groups = 'drop'
  ) %>%
  mutate(
    ci_low = diff - 1.96 * se_pooled,
    ci_high = diff + 1.96 * se_pooled
  )

# 4. 统一排序：按差异大小降序排列 --------------------------------------------
taxa_sort <- diff_df %>% arrange(diff) %>% pull(Taxa_clean)
plot_df$Taxa_clean <- factor(plot_df$Taxa_clean, levels = taxa_sort)
diff_df$Taxa_clean <- factor(diff_df$Taxa_clean, levels = taxa_sort)

# 5. 绘制左图：丰度柱状图 + 显著性字母 ----------------------------------------
p1 <- ggplot(plot_df, aes(x = Mean * 100, y = Taxa_clean, fill = Plant)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7, color = "black", size = 0.2) +
  geom_text(aes(label = Letter), 
            position = position_dodge(width = 0.8), 
            hjust = -0.3, size = 3) +
  scale_fill_manual(values = c("Tree" = "#D73027", "Shrub" = "#FDB863", "Grass" = "#4575B4")) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.2))) +
  labs(x = "Relative Abundance (%)", y = NULL, fill = "Plant Type") +
  theme_minimal(base_size = 10) +
  theme(
    axis.text.y = element_text(face = "italic"),
    panel.grid.major.y = element_blank(),
    legend.position = "top"
  )

# 6. 绘制右图：差异及 95% 置信区间 -------------------------------------------
p2 <- ggplot(diff_df, aes(x = diff, y = Taxa_clean)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0.2, size = 0.5) +
  geom_point(color = "#D73027", size = 2) +
  labs(x = "Max Difference (%)", y = NULL) +
  theme_minimal(base_size = 10) +
  theme(
    axis.text.y = element_blank(),
    panel.grid.major.y = element_blank()
  )

# 7. 组合并添加面板标题 -----------------------------------------------------
combined_plot <- plot_grid(p1, p2, align = "h", rel_widths = c(2.2, 1))
final_plot <- plot_grid(
  ggdraw() + draw_label("Fig. B: Significant Phylum (ANOVA)", fontface = "bold", x = 0, hjust = 0),
  combined_plot,
  ncol = 1, rel_heights = c(0.05, 1)
)
combined_plot
# 8. 保存结果 --------------------------------------------------------------

# 保存高清图片
ggsave("Bacteria_Sig_Phylum_Plot.pdf", final_plot, width = 8, height = 9, device = cairo_pdf)
ggsave("Bacteria_Sig_Phylum_Plot.png", final_plot, width = 8, height = 9, dpi = 300)

# 保存清洗后的汇总表格
final_table <- merged_df %>%
  select(Taxa, Group, Mean, SD, SE, Letter, Significance) %>%
  arrange(Taxa, factor(Group, levels = group_order))

write.csv(final_table, "Bacteria_Phylum_ANOVA_Final_Table.csv", row.names = FALSE)

# 保存显著性字母矩阵 (宽表形式，方便写论文)
letter_matrix <- dcast(final_table, Taxa ~ Group, value.var = "Letter")
write.csv(letter_matrix, "Bacteria_Phylum_Significance_Letters.csv", row.names = FALSE)

cat("恭喜！图片和表格已成功保存至当前工作目录。\n")
# ==========================================================================
# Bacteria Order 显著性分析与可视化完整流程
# ==========================================================================
#Fig.4b Bacteria anova Order####
library(dplyr)
library(ggplot2)
library(cowplot)
library(reshape2)

# 1. 数据提取与核心合并 (解决列名不匹配问题) -----------------------------------
t16<- trans_diff$new(dataset = filtered_data, method = "anova", group = "Plant", 
                     taxa_level = "Order", filter_thres = 0.0000001)

df_abund <- t16$res_abund
df_diff <- t16$res_diff
#设置排列顺序
group_order <- c("Tree", "Shrub", "Grass")

# 自动统一分组列名：如果 df_abund 里的列名是 "Plant"，统一改为 "Group"
if ("Plant" %in% colnames(df_abund)) {
  df_abund <- df_abund %>% rename(Group = Plant)
}

# 双键精确合并 (Taxa + Group)
merged_df <- df_abund %>%
  left_join(df_diff %>% select(Taxa, Group, Letter, Significance), 
            by = c("Taxa", "Group")) %>%
  mutate(Plant = factor(Group, levels = group_order))

# 2. 筛选具有显著差异的 Order -----------------------------------------------
# 规则：在不同植物类型间，字母标注不完全一致的物种
sig_taxa <- merged_df %>%
  group_by(Taxa) %>%
  summarise(n_letters = n_distinct(Letter), .groups = 'drop') %>%
  filter(n_letters > 1) %>%
  pull(Taxa)

# 准备绘图数据
plot_df <- merged_df %>%
  filter(Taxa %in% sig_taxa) %>%
  # 清理分类名称，仅保留属名
  mutate(Taxa_clean = gsub(".*o__", "", Taxa)) %>%
  mutate(Taxa_clean = ifelse(Taxa_clean == "" | is.na(Taxa_clean), "Unclassified", Taxa_clean))

# 3. 计算差异 (Max-Min) 与置信区间 -------------------------------------------
diff_df <- plot_df %>%
  group_by(Taxa, Taxa_clean) %>%
  summarise(
    max_mean = max(Mean),
    min_mean = min(Mean),
    diff = (max_mean - min_mean) * 100,  # 转换为百分比
    se_pooled = sqrt(mean(SE^2, na.rm = TRUE)) * 100,
    .groups = 'drop'
  ) %>%
  mutate(
    ci_low = diff - 1.96 * se_pooled,
    ci_high = diff + 1.96 * se_pooled
  )

# 4. 统一排序：按差异大小降序排列 --------------------------------------------
taxa_sort <- diff_df %>% arrange(diff) %>% pull(Taxa_clean)
plot_df$Taxa_clean <- factor(plot_df$Taxa_clean, levels = taxa_sort)
diff_df$Taxa_clean <- factor(diff_df$Taxa_clean, levels = taxa_sort)

# 5. 绘制左图：丰度柱状图 + 显著性字母 ----------------------------------------
p1 <- ggplot(plot_df, aes(x = Mean * 100, y = Taxa_clean, fill = Plant)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7, color = "black", size = 0.2) +
  geom_text(aes(label = Letter), 
            position = position_dodge(width = 0.8), 
            hjust = -0.3, size = 3) +
  scale_fill_manual(values = c("Tree" = "#D73027", "Shrub" = "#FDB863", "Grass" = "#4575B4")) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.2))) +
  labs(x = "Relative Abundance (%)", y = NULL, fill = "Plant Type") +
  theme_minimal(base_size = 10) +
  theme(
    axis.text.y = element_text(face = "italic"),
    panel.grid.major.y = element_blank(),
    legend.position = "top"
  )

# 6. 绘制右图：差异及 95% 置信区间 -------------------------------------------
p2 <- ggplot(diff_df, aes(x = diff, y = Taxa_clean)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0.2, size = 0.5) +
  geom_point(color = "#D73027", size = 2) +
  labs(x = "Max Difference (%)", y = NULL) +
  theme_minimal(base_size = 10) +
  theme(
    axis.text.y = element_blank(),
    panel.grid.major.y = element_blank()
  )

# 7. 组合并添加面板标题 -----------------------------------------------------
combined_plot <- plot_grid(p1, p2, align = "h", rel_widths = c(2.2, 1))
final_plot <- plot_grid(
  ggdraw() + draw_label("Fig. B: Significant Order (ANOVA)", fontface = "bold", x = 0, hjust = 0),
  combined_plot,
  ncol = 1, rel_heights = c(0.05, 1)
)
combined_plot
# 8. 保存结果 --------------------------------------------------------------

# 保存高清图片
ggsave("Bacteria_Sig_Order_Plot.pdf", final_plot, width = 8, height = 9, device = cairo_pdf)
ggsave("Bacteria_Sig_Order_Plot.png", final_plot, width = 8, height = 9, dpi = 300)

# 保存清洗后的汇总表格
final_table <- merged_df %>%
  select(Taxa, Group, Mean, SD, SE, Letter, Significance) %>%
  arrange(Taxa, factor(Group, levels = group_order))

write.csv(final_table, "Bacteria_Order_ANOVA_Final_Table.csv", row.names = FALSE)

# 保存显著性字母矩阵 (宽表形式，方便写论文)
letter_matrix <- dcast(final_table, Taxa ~ Group, value.var = "Letter")
write.csv(letter_matrix, "Bacteria_Order_Significance_Letters.csv", row.names = FALSE)

cat("恭喜！图片和表格已成功保存至当前工作目录。\n")
# ==========================================================================
# Bacteria Genus 显著性分析与可视化完整流程
# ==========================================================================
#Fig.4b Bacteria anova Genus####
library(dplyr)
library(ggplot2)
library(cowplot)
library(reshape2)

# 1. 数据提取与核心合并 (解决列名不匹配问题) -----------------------------------
t16<- trans_diff$new(dataset = filtered_data, method = "anova", group = "Plant", 
                     taxa_level = "Genus", filter_thres = 0.001)
df_abund <- t16$res_abund
df_diff <- t16$res_diff
#设置排列顺序
group_order <- c("Tree", "Shrub", "Grass")

# 自动统一分组列名：如果 df_abund 里的列名是 "Plant"，统一改为 "Group"
if ("Plant" %in% colnames(df_abund)) {
  df_abund <- df_abund %>% rename(Group = Plant)
}

# 双键精确合并 (Taxa + Group)
merged_df <- df_abund %>%
  left_join(df_diff %>% select(Taxa, Group, Letter, Significance), 
            by = c("Taxa", "Group")) %>%
  mutate(Plant = factor(Group, levels = group_order))

# 2. 筛选具有显著差异的 Genus -----------------------------------------------
# 规则：在不同植物类型间，字母标注不完全一致的物种
sig_taxa <- merged_df %>%
  group_by(Taxa) %>%
  summarise(n_letters = n_distinct(Letter), .groups = 'drop') %>%
  filter(n_letters > 1) %>%
  pull(Taxa)

# 准备绘图数据
plot_df <- merged_df %>%
  filter(Taxa %in% sig_taxa) %>%
  # 清理分类名称，仅保留属名
  mutate(Taxa_clean = gsub(".*g__", "", Taxa)) %>%
  mutate(Taxa_clean = ifelse(Taxa_clean == "" | is.na(Taxa_clean), "Unclassified", Taxa_clean))

# 3. 计算差异 (Max-Min) 与置信区间 -------------------------------------------
diff_df <- plot_df %>%
  group_by(Taxa, Taxa_clean) %>%
  summarise(
    max_mean = max(Mean),
    min_mean = min(Mean),
    diff = (max_mean - min_mean) * 100,  # 转换为百分比
    se_pooled = sqrt(mean(SE^2, na.rm = TRUE)) * 100,
    .groups = 'drop'
  ) %>%
  mutate(
    ci_low = diff - 1.96 * se_pooled,
    ci_high = diff + 1.96 * se_pooled
  )

# 4. 统一排序：按差异大小降序排列 --------------------------------------------
taxa_sort <- diff_df %>% arrange(diff) %>% pull(Taxa_clean)
plot_df$Taxa_clean <- factor(plot_df$Taxa_clean, levels = taxa_sort)
diff_df$Taxa_clean <- factor(diff_df$Taxa_clean, levels = taxa_sort)

# 5. 绘制左图：丰度柱状图 + 显著性字母 ----------------------------------------
p1 <- ggplot(plot_df, aes(x = Mean * 100, y = Taxa_clean, fill = Plant)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7, color = "black", size = 0.2) +
  geom_text(aes(label = Letter), 
            position = position_dodge(width = 0.8), 
            hjust = -0.3, size = 3) +
  scale_fill_manual(values = c("Tree" = "#D73027", "Shrub" = "#FDB863", "Grass" = "#4575B4")) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.2))) +
  labs(x = "Relative Abundance (%)", y = NULL, fill = "Plant Type") +
  theme_minimal(base_size = 10) +
  theme(
    axis.text.y = element_text(face = "italic"),
    panel.grid.major.y = element_blank(),
    legend.position = "top"
  )

# 6. 绘制右图：差异及 95% 置信区间 -------------------------------------------
p2 <- ggplot(diff_df, aes(x = diff, y = Taxa_clean)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0.2, size = 0.5) +
  geom_point(color = "#D73027", size = 2) +
  labs(x = "Max Difference (%)", y = NULL) +
  theme_minimal(base_size = 10) +
  theme(
    axis.text.y = element_blank(),
    panel.grid.major.y = element_blank()
  )

# 7. 组合并添加面板标题 -----------------------------------------------------
combined_plot <- plot_grid(p1, p2, align = "h", rel_widths = c(2.2, 1))
final_plot <- plot_grid(
  ggdraw() + draw_label("Fig. B: Significant Genus (ANOVA)", fontface = "bold", x = 0, hjust = 0),
  combined_plot,
  ncol = 1, rel_heights = c(0.05, 1)
)
combined_plot
# 8. 保存结果 --------------------------------------------------------------

# 保存高清图片
ggsave("Bacteria_Sig_Genus_Plot.pdf", final_plot, width = 8, height = 9, device = cairo_pdf)
ggsave("Bacteria_Sig_Genus_Plot.png", final_plot, width = 8, height = 9, dpi = 300)

# 保存清洗后的汇总表格
final_table <- merged_df %>%
  select(Taxa, Group, Mean, SD, SE, Letter, Significance) %>%
  arrange(Taxa, factor(Group, levels = group_order))

write.csv(final_table, "Bacteria_Genus_ANOVA_Final_Table.csv", row.names = FALSE)

# 保存显著性字母矩阵 (宽表形式，方便写论文)
letter_matrix <- dcast(final_table, Taxa ~ Group, value.var = "Letter")
write.csv(letter_matrix, "Bacteria_Genus_Significance_Letters.csv", row.names = FALSE)

cat("恭喜！图片和表格已成功保存至当前工作目录。\n")
# diff.Phylum Order Genus批量运行代码####
# 加载必要的库
library(dplyr)
library(ggplot2)
library(cowplot)
library(reshape2)
library(microeco) # 假设你使用的是 microeco 包

# ==========================================================================
# 1. 预处理数据 (仅需运行一次)
# ==========================================================================
filtered_data <- clone(mt)
filtered_data$filter_taxa(rel_abund = 0.001, freq = 0.1)
filtered_data$tax_table <- subset(filtered_data$tax_table, Domain == "d__Bacteria")
filtered_data$cal_abund()

# ==========================================================================
# 2. 定义批量分析绘图函数
# ==========================================================================
run_taxa_analysis <- function(dataset, level, group_col = "Plant", group_order = c("Tree", "Shrub", "Grass")) {
  
  cat(paste0("\n正在处理层级: ", level, " ...\n"))
  
  # 1. 差异分析
  # 针对不同层级设置不同的过滤阈值（可选）
  thres <- if(level == "Genus") 0.001 else 0.0000001
  
  t_diff <- trans_diff$new(dataset = dataset, method = "anova", 
                           group = group_col, taxa_level = level, filter_thres = thres)
  
  df_abund <- t_diff$res_abund
  df_diff <- t_diff$res_diff
  
  # 统一列名
  if (group_col %in% colnames(df_abund)) {
    df_abund <- df_abund %>% rename(Group = !!sym(group_col))
  }
  
  # 数据合并
  merged_df <- df_abund %>%
    left_join(df_diff %>% select(Taxa, Group, Letter, Significance), by = c("Taxa", "Group")) %>%
    mutate(Plant = factor(Group, levels = group_order))
  
  # 筛选显著差异物种
  sig_taxa <- merged_df %>%
    group_by(Taxa) %>%
    summarise(n_letters = n_distinct(Letter), .groups = 'drop') %>%
    filter(n_letters > 1) %>%
    pull(Taxa)
  
  if(length(sig_taxa) == 0) {
    cat(paste0("提示: ", level, " 层级下没有发现显著差异物种。\n"))
    return(NULL)
  }
  
  # 清理物种名称前缀 (p__, o__, g__)
  prefix <- paste0(".*", tolower(substr(level, 1, 1)), "__")
  plot_df <- merged_df %>%
    filter(Taxa %in% sig_taxa) %>%
    mutate(Taxa_clean = gsub(prefix, "", Taxa)) %>%
    mutate(Taxa_clean = ifelse(Taxa_clean == "" | is.na(Taxa_clean), "Unclassified", Taxa_clean))
  
  # 计算差异与置信区间
  diff_df <- plot_df %>%
    group_by(Taxa, Taxa_clean) %>%
    summarise(
      max_mean = max(Mean),
      min_mean = min(Mean),
      diff = (max_mean - min_mean) * 100,
      se_pooled = sqrt(mean(SE^2, na.rm = TRUE)) * 100,
      .groups = 'drop'
    ) %>%
    mutate(ci_low = diff - 1.96 * se_pooled, ci_high = diff + 1.96 * se_pooled)
  
  # 排序
  taxa_sort <- diff_df %>% arrange(diff) %>% pull(Taxa_clean)
  plot_df$Taxa_clean <- factor(plot_df$Taxa_clean, levels = taxa_sort)
  diff_df$Taxa_clean <- factor(diff_df$Taxa_clean, levels = taxa_sort)
  
  # 绘图 P1 (柱状图)
  p1 <- ggplot(plot_df, aes(x = Mean * 100, y = Taxa_clean, fill = Plant)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.7, color = "black", size = 0.2) +
    geom_text(aes(label = Letter), position = position_dodge(width = 0.8), hjust = -0.3, size = 3) +
    scale_fill_manual(values = c("Tree" = "#D73027", "Shrub" = "#FDB863", "Grass" = "#4575B4")) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.2))) +
    labs(x = "Relative Abundance (%)", y = NULL, fill = "Plant Type") +
    theme_minimal(base_size = 10) +
    theme(axis.text.y = element_text(face = "italic"), panel.grid.major.y = element_blank(), legend.position = "top")
  
  # 绘图 P2 (差异图)
  p2 <- ggplot(diff_df, aes(x = diff, y = Taxa_clean)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
    geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0.2, size = 0.5) +
    geom_point(color = "#D73027", size = 2) +
    labs(x = "Max Difference (%)", y = NULL) +
    theme_minimal(base_size = 10) +
    theme(axis.text.y = element_blank(), panel.grid.major.y = element_blank())
  
  # 合并并保存
  combined_plot <- plot_grid(p1, p2, align = "h", rel_widths = c(2.2, 1))
  final_plot <- plot_grid(
    ggdraw() + draw_label(paste0("Significant ", level, " (ANOVA)"), fontface = "bold", x = 0, hjust = 0),
    combined_plot, ncol = 1, rel_heights = c(0.05, 1)
  )
  
  # 文件保存路径
  file_name <- paste0("Bacteria_Sig_", level)
  ggsave(paste0(file_name, ".png"), final_plot, width = 8, height = 9, dpi = 300)
  write.csv(merged_df, paste0(file_name, "_Full_Table.csv"), row.names = FALSE)
  
  cat(paste0("完成: ", level, " 结果已保存。\n"))
}

# ==========================================================================
# 3. 执行批量循环
# ==========================================================================
target_levels <- c("Phylum", "Order", "Genus")

lapply(target_levels, function(x) run_taxa_analysis(filtered_data, x))

cat("\n所有层级分析已全部完成！\n")
# ANCOM-BC2 一组进行比较，选出显著差异####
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
Bacteria <- clone(mt)
# Filter the taxa table to include only Bacteria
Bacteria$tax_table <- subset(Bacteria$tax_table, Domain == "d__Bacteria")
# Tidy the dataset after filtering
Bacteria$tidy_dataset()
mt_sub <- Bacteria$clone()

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
#Claude4.5####
#A5合并到一张图中 - 优化16S标签显示top10####
# 1. Load necessary libraries####
library(microeco)
library(ggplot2)
library(ggrepel)
library(gridExtra)
library(grid)

# 2. Prepare the dataset for analysis########
Bacteria <- clone(mt)
Bacteria$tax_table <- subset(Bacteria$tax_table, Domain == "d__Bacteria")
Bacteria$tidy_dataset()
Bacteria
Bacteria$cal_abund()
class(Bacteria$taxa_abund)
Bacteria$save_abund(dirpath = "Bacteria_abund")
mt_sub <- Bacteria$clone()

# Define the three pairwise comparisons
comparisons <- list(
  c("Tree", "Shrub"),
  c("Tree", "Grass"),
  c("Shrub", "Grass")
)

# Initialize a list to store the ANCOM-BC2 results
t_results <- list()

# 3. Perform pairwise differential abundance analysis using a loop######
for (comp in comparisons) {
  mt_temp <- mt_sub$clone()
  mt_temp$sample_table <- mt_temp$sample_table[mt_temp$sample_table$Plant %in% comp, ]
  mt_temp$otu_table <- mt_temp$otu_table[, rownames(mt_temp$sample_table)]
  
  t_result <- trans_diff$new(
    dataset = mt_temp,
    method = "ancombc2",
    group = "Plant",
    taxa_level = "Genus",
    filter_thres = 0.0000001
  )
  
  t_results[[paste(comp[1], comp[2], sep = "_vs_")]] <- t_result
}

# 4. Enhanced custom function with optimized 16S labeling####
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
  
  # Optimized function for 16S taxa labeling
  extract_best_taxa_label <- function(taxa_string) {
    # Remove any leading/trailing whitespace
    taxa_string <- trimws(taxa_string)
    
    # Extract different taxonomic levels
    genus_match <- regmatches(taxa_string, regexpr("g__[^|;]+", taxa_string))
    family_match <- regmatches(taxa_string, regexpr("f__[^|;]+", taxa_string))
    order_match <- regmatches(taxa_string, regexpr("o__[^|;]+", taxa_string))
    
    # Priority: Genus > Family > Order
    if (length(genus_match) > 0) {
      genus <- sub("g__", "", genus_match)
      # Check if genus is not empty, "uncultured", "unclassified" or similar
      if (nchar(genus) > 0 && 
          !grepl("uncultured|unclassified|unidentified|unknown|Incertae", genus, ignore.case = TRUE)) {
        return(genus)
      }
    }
    
    # If genus is not informative, try family
    if (length(family_match) > 0) {
      family <- sub("f__", "", family_match)
      if (nchar(family) > 0 && 
          !grepl("uncultured|unclassified|unidentified|unknown|Incertae", family, ignore.case = TRUE)) {
        return(paste0(family, " (f)"))
      }
    }
    
    # If family is not informative, try order
    if (length(order_match) > 0) {
      order <- sub("o__", "", order_match)
      if (nchar(order) > 0 && 
          !grepl("uncultured|unclassified|unidentified|unknown|Incertae", order, ignore.case = TRUE)) {
        return(paste0(order, " (o)"))
      }
    }
    
    # If nothing works, return a shortened version of the original
    return(substr(taxa_string, 1, 20))
  }
  
  # Prepare labels for top taxa
  res$label <- ""
  sig_res <- res[res$Significance != ns_label, ]
  if (nrow(sig_res) > 0) {
    if (show_all_sig) {
      res$label[res$Significance != ns_label] <- sapply(res$Taxa[res$Significance != ns_label], 
                                                        extract_best_taxa_label)
    } else {
      sig_res <- sig_res[order(abs(sig_res$lfc), decreasing = TRUE), ]
      sig_res <- sig_res[!duplicated(sig_res$Taxa), ]
      top_taxa <- head(sig_res, min(top_n, nrow(sig_res)))
      res$label[match(top_taxa$Taxa, res$Taxa)] <- sapply(top_taxa$Taxa, extract_best_taxa_label)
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

# 5. Generate all three volcano plots#####
plot_list <- list()
for (comp in names(t_results)) {
  comparison <- strsplit(comp, "_vs_")[[1]]
  base <- comparison[1]
  other <- comparison[2]
  plot_list[[comp]] <- plot_volcano_label(t_results[[comp]], base, other, 
                                          padj_thresh = 0.05, lfc_thresh = 0.3, 
                                          top_n = 10)
}

# 6. Combine plots into one row on A5 paper######
# A5 dimensions: 148mm x 210mm (5.83 x 8.27 inches) in landscape becomes 210mm x 148mm
combined_plot <- grid.arrange(
  grobs = plot_list,
  ncol = 3,
  nrow = 1
)

# 7. Save combined plot to A5 landscape#######
ggsave("volcano_combined_A5_landscape.png", 
       plot = combined_plot, 
       width = 210, height = 148, units = "mm", 
       dpi = 600, bg = "white")

ggsave("volcano_combined_A5_landscape.pdf", 
       plot = combined_plot, 
       width = 210, height = 148, units = "mm", 
       device = cairo_pdf)

print("Combined volcano plots saved as A5 landscape (210mm x 148mm)")
print("Labels optimized for 16S: Genus > Family (f) > Order (o)")

#A5合并到一张图中 - 优化16S标签显示各自top5####
# 1. Load necessary libraries####
library(microeco)
library(ggplot2)
library(ggrepel)
library(gridExtra)
library(grid)

# 2. Prepare the dataset for analysis########
Bacteria <- clone(mt)
Bacteria$tax_table <- subset(Bacteria$tax_table, Domain == "d__Bacteria")
Bacteria$tidy_dataset()
Bacteria
Bacteria$cal_abund()
class(Bacteria$taxa_abund)
Bacteria$save_abund(dirpath = "Bacteria_abund")
mt_sub <- Bacteria$clone()

# Define the three pairwise comparisons
comparisons <- list(
  c("Tree", "Shrub"),
  c("Tree", "Grass"),
  c("Shrub", "Grass")
)

# Initialize a list to store the ANCOM-BC2 results
t_results <- list()

# 3. Perform pairwise differential abundance analysis using a loop######
for (comp in comparisons) {
  mt_temp <- mt_sub$clone()
  mt_temp$sample_table <- mt_temp$sample_table[mt_temp$sample_table$Plant %in% comp, ]
  mt_temp$otu_table <- mt_temp$otu_table[, rownames(mt_temp$sample_table)]
  
  t_result <- trans_diff$new(
    dataset = mt_temp,
    method = "ancombc2",
    group = "Plant",
    taxa_level = "Genus",
    filter_thres = 0.0000001
  )
  
  t_results[[paste(comp[1], comp[2], sep = "_vs_")]] <- t_result
}

# 4. Enhanced custom function with optimized 16S labeling####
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
  
  # Optimized function for 16S taxa labeling
  extract_best_taxa_label <- function(taxa_string) {
    # Remove any leading/trailing whitespace
    taxa_string <- trimws(taxa_string)
    
    # Extract different taxonomic levels
    genus_match <- regmatches(taxa_string, regexpr("g__[^|;]+", taxa_string))
    family_match <- regmatches(taxa_string, regexpr("f__[^|;]+", taxa_string))
    order_match <- regmatches(taxa_string, regexpr("o__[^|;]+", taxa_string))
    
    # Priority: Genus > Family > Order
    if (length(genus_match) > 0) {
      genus <- sub("g__", "", genus_match)
      # Check if genus is not empty, "uncultured", "unclassified" or similar
      if (nchar(genus) > 0 && 
          !grepl("uncultured|unclassified|unidentified|unknown|Incertae", genus, ignore.case = TRUE)) {
        return(genus)
      }
    }
    
    # If genus is not informative, try family
    if (length(family_match) > 0) {
      family <- sub("f__", "", family_match)
      if (nchar(family) > 0 && 
          !grepl("uncultured|unclassified|unidentified|unknown|Incertae", family, ignore.case = TRUE)) {
        return(paste0(family, " (f)"))
      }
    }
    
    # If family is not informative, try order
    if (length(order_match) > 0) {
      order <- sub("o__", "", order_match)
      if (nchar(order) > 0 && 
          !grepl("uncultured|unclassified|unidentified|unknown|Incertae", order, ignore.case = TRUE)) {
        return(paste0(order, " (o)"))
      }
    }
    
    # If nothing works, return a shortened version of the original
    return(substr(taxa_string, 1, 20))
  }
  
  # Prepare labels for top taxa - ensure balanced representation
  res$label <- ""
  sig_res <- res[res$Significance != ns_label, ]
  if (nrow(sig_res) > 0) {
    if (show_all_sig) {
      res$label[res$Significance != ns_label] <- sapply(res$Taxa[res$Significance != ns_label], 
                                                        extract_best_taxa_label)
    } else {
      # Separate enriched taxa by direction
      up_sig <- sig_res[sig_res$Significance == up_label, ]
      down_sig <- sig_res[sig_res$Significance == down_label, ]
      
      # Get top N/2 from each direction based on |LFC|
      n_per_group <- ceiling(top_n / 2)
      
      top_up <- data.frame()
      top_down <- data.frame()
      
      if (nrow(up_sig) > 0) {
        up_sig <- up_sig[order(abs(up_sig$lfc), decreasing = TRUE), ]
        up_sig <- up_sig[!duplicated(up_sig$Taxa), ]
        top_up <- head(up_sig, min(n_per_group, nrow(up_sig)))
      }
      
      if (nrow(down_sig) > 0) {
        down_sig <- down_sig[order(abs(down_sig$lfc), decreasing = TRUE), ]
        down_sig <- down_sig[!duplicated(down_sig$Taxa), ]
        top_down <- head(down_sig, min(n_per_group, nrow(down_sig)))
      }
      
      # Combine top taxa from both directions
      top_taxa <- rbind(top_up, top_down)
      
      if (nrow(top_taxa) > 0) {
        res$label[match(top_taxa$Taxa, res$Taxa)] <- sapply(top_taxa$Taxa, extract_best_taxa_label)
      }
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

# 5. Generate all three volcano plots#####
plot_list <- list()
for (comp in names(t_results)) {
  comparison <- strsplit(comp, "_vs_")[[1]]
  base <- comparison[1]
  other <- comparison[2]
  plot_list[[comp]] <- plot_volcano_label(t_results[[comp]], base, other, 
                                          padj_thresh = 0.05, lfc_thresh = 0.3, 
                                          top_n = 10)
}

# 6. Combine plots into one row on A5 paper######
# A5 dimensions: 148mm x 210mm (5.83 x 8.27 inches) in landscape becomes 210mm x 148mm
combined_plot <- grid.arrange(
  grobs = plot_list,
  ncol = 3,
  nrow = 1
)

# 7. Save combined plot to A5 landscape#######
ggsave("volcano_combined_A5_landscape.png", 
       plot = combined_plot, 
       width = 210, height = 148, units = "mm", 
       dpi = 600, bg = "white")

ggsave("volcano_combined_A5_landscape.pdf", 
       plot = combined_plot, 
       width = 210, height = 148, units = "mm", 
       device = cairo_pdf)

print("Combined volcano plots saved as A5 landscape (210mm x 148mm)")
print("Labels optimized for 16S: Genus > Family (f) > Order (o)")

##########################################################
#########-----Archaea Green Space Plant type----##########
#3.Archaea group####
Archaea<-clone(mt)
Archaea$tax_table <- subset(Archaea $tax_table, Domain == "d__Archaea")
Archaea$tidy_dataset()
Archaea 
#Archaea$cal_abund()
Archaea$cal_abund(rel = TRUE)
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
tmp <- Archaea$merge_samples("Plant")
t13 <- trans_venn$new(tmp, ratio = "seqratio")
g9<-t13$plot_venn()
g9
ggsave("3.1.venn_groupArchaea.pdf", g9, width = 16, height = 10)
ggsave("3.1.venn_groupArchaea.png", g9, width = 16, height = 10)
#3.Archaea a diversity####
t14 <- trans_alpha$new(dataset = Archaea, group = "Plant")
t14$cal_diff(method = "anova", formula = "Plant")
head(t14$res_diff)
t14$cal_diff(method = "wilcox")
t14$cal_diff(method = "anova")
p1<-t14$plot_alpha(measure = "Chao1", shape = "Plant", add = "jitter", y_start = 0.1, y_increase = 0.1)
p2<-t14$plot_alpha(measure = "Fisher", shape = "Plant", add = "jitter", y_start = 0.1, y_increase = 0.1)
p3<-t14$plot_alpha(measure = "Shannon", shape = "Plant", add = "jitter", y_start = 0.1, y_increase = 0.1)
p4<-t14$plot_alpha(measure = "Simpson", shape = "Plant", add = "jitter", y_start = 0.1, y_increase = 0.1)
combined_plot <- ggarrange(p1, p2, p3, p4, 
                           labels = c("A", "B", "C", "D"), # ????????????
                           ncol = 2, nrow = 2) # ??????????????????
combined_plot
ggsave("3.2 a_diversity_groupArchaea.pdf", combined_plot, width = 16, height = 10)
ggsave("3.2 a_diversity_groupArchaea.png", combined_plot, width = 16, height = 10)
#3.PCoA b diversity####
library(microeco)
library(magrittr)
library(ggplot2)
library(aplot)
library(scales) # 用于 number_format
# Clone dataset and perform PCoA
dataset <- clone(Archaea)
t1 <- trans_beta$new(dataset = dataset, group = "Plant", measure = "bray")
t1$cal_ordination(method = "PCoA")
# Extract axis scores and perform differential testing
tmp <- t1$res_ordination$scores
t1$res_ordination$eig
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
ggsave("3.2 β_diversity_box_Archaea.pdf", g2, width = 5, height= 4)
ggsave("3.2 β_diversity_box_Archaea.png", g2, width = 5, height= 4)
tmp <- clone(Archaea)
tmp$sample_table %<>% subset(Plant %in% c("Tree","Shrub","Grass"))
tmp$tidy_dataset()
t1 <- trans_beta$new(dataset = tmp, group = "Plant")
g10<-t1$plot_clustering(group = "Plant", replace_name = c("Plant"))
g10
ggsave("3.4 distence_Archaea.pdf", g10, width = 16, height= 10)
ggsave("3.4 distence_Archaea.png", g10, width = 16, height= 10)
#3.Abundance####
#p Conditons.T
t7 <- trans_abund$new(dataset = Archaea, taxrank = "Order", ntaxa = 100,groupmean = "Plant")
g7 <- t7$plot_bar(bar_full = FALSE, clustering = FALSE, 
                  others_color = "grey70", legend_text_italic = FALSE)+ 
  theme_classic() + 
  theme(axis.title.y = element_text(size = 18),
        axis.text.x = element_text(angle = 30, hjust = 1, size = 8))
g7
ggsave("3.0 Order15_plot_Archaea.png", g7, width = 5, height = 4)
ggsave("3.0 Order15_plot_Archaea.pdf", g7, width = 5, height = 4)
t7 <- trans_abund$new(dataset = Archaea, taxrank = "Phylum", ntaxa = 100,groupmean = "Plant")
g7 <- t7$plot_bar(bar_full = FALSE, clustering = FALSE, 
                  others_color = "grey70", legend_text_italic = FALSE)+ 
  theme_classic() + 
  theme(axis.title.y = element_text(size = 18),
        axis.text.x = element_text(angle = 30, hjust = 1, size = 8))
g7
ggsave("3.0 Phylum_plot_Archaea.png", g7, width = 12, height = 6)
ggsave("3.0 Phylum_plot_Archaea.pdf", g7, width = 12, height = 6)
#2.Archaea Abundance####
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
t1 <- trans_abund$new(dataset = filtered_data, taxrank = "Phylum", ntaxa = 10, groupmean = "Plant")
g7 <- t1$plot_bar(others_color = "grey70", legend_text_italic = FALSE)
g7 + theme_classic() + theme(axis.title.y = element_text(size = 18))
ggsave("3.0 Phylum10_barplot_Archaea.png", g7, width = 3, height = 4)
ggsave("3.0 Phylum10_barplot_Archaea.pdf", g7, width = 3, height = 4)
#Fig.4a donut and radar charts####
t1 <- trans_abund$new(dataset = filtered_data, taxrank = "Phylum", ntaxa = 10, groupmean = "Plant")
t1$plot_donut(label = FALSE)
g7 <-t1$plot_donut(label = TRUE)
g7
ggsave("3.0 Phylum10_donutplot_Archaea.png", g7, width = 5, height = 4)
ggsave("3.0 Phylum10_donutplot_Archaea.pdf", g7, width = 5, height = 4)
#Fig.5a Archaea Order level####
#Fig.5a donut and radar charts####
t1 <- trans_abund$new(dataset = filtered_data, taxrank = "Order", ntaxa = 10, groupmean = "Plant")
t1$plot_donut(label = FALSE)
g7 <-t1$plot_donut(label = TRUE)
g7
ggsave("3.0 Order10_donutplot_Archaea.png", g7, width = 5, height = 4)
ggsave("3.0 Order10_donutplot_Archaea.pdf", g7, width = 5, height = 4)
################------Archaea diff-----#####################
#Fig.4&5 filtered_Bacteria1% 0.01####
# In this example, the relative abundance threshold is 0.001
# occurrence frequency 0.1; 10% samples should have the target features
filtered_data <- clone(mt)
filtered_data$filter_taxa(rel_abund = 0.0000001, freq = 0.01)
filtered_data$tax_table <- subset(filtered_data$tax_table, Domain == "d__Archaea")
filtered_data
#filtered_data$cal_abund()
filtered_data$cal_abund(rel = TRUE)
## return taxa_abund list in the object
class(filtered_data$taxa_abund)
#save the taxa abundance file
filtered_data$save_abund(dirpath = "filtered_Archaea_abund")
ls(filtered_data)

# ==========================================================================
# Archaea Phylum 显著性分析与可视化完整流程
# ==========================================================================
#Fig.4b Archaea anova Phylum####
library(dplyr)
library(ggplot2)
library(cowplot)
library(reshape2)

# 1. 数据提取与核心合并 (解决列名不匹配问题) -----------------------------------
t16<- trans_diff$new(dataset = filtered_data, method = "anova", group = "Plant", 
                     taxa_level = "Phylum", filter_thres = 0.0000001)

df_abund <- t16$res_abund
df_diff <- t16$res_diff
#设置排列顺序
group_order <- c("Tree", "Shrub", "Grass")

# 自动统一分组列名：如果 df_abund 里的列名是 "Plant"，统一改为 "Group"
if ("Plant" %in% colnames(df_abund)) {
  df_abund <- df_abund %>% rename(Group = Plant)
}

# 双键精确合并 (Taxa + Group)
merged_df <- df_abund %>%
  left_join(df_diff %>% select(Taxa, Group, Letter, Significance), 
            by = c("Taxa", "Group")) %>%
  mutate(Plant = factor(Group, levels = group_order))

# 2. 筛选具有显著差异的 Phylum -----------------------------------------------
# 规则：在不同植物类型间，字母标注不完全一致的物种
sig_taxa <- merged_df %>%
  group_by(Taxa) %>%
  summarise(n_letters = n_distinct(Letter), .groups = 'drop') %>%
  filter(n_letters > 1) %>%
  pull(Taxa)

# 准备绘图数据
plot_df <- merged_df %>%
  filter(Taxa %in% sig_taxa) %>%
  # 清理分类名称，仅保留属名
  mutate(Taxa_clean = gsub(".*p__", "", Taxa)) %>%
  mutate(Taxa_clean = ifelse(Taxa_clean == "" | is.na(Taxa_clean), "Unclassified", Taxa_clean))

# 3. 计算差异 (Max-Min) 与置信区间 -------------------------------------------
diff_df <- plot_df %>%
  group_by(Taxa, Taxa_clean) %>%
  summarise(
    max_mean = max(Mean),
    min_mean = min(Mean),
    diff = (max_mean - min_mean) * 100,  # 转换为百分比
    se_pooled = sqrt(mean(SE^2, na.rm = TRUE)) * 100,
    .groups = 'drop'
  ) %>%
  mutate(
    ci_low = diff - 1.96 * se_pooled,
    ci_high = diff + 1.96 * se_pooled
  )

# 4. 统一排序：按差异大小降序排列 --------------------------------------------
taxa_sort <- diff_df %>% arrange(diff) %>% pull(Taxa_clean)
plot_df$Taxa_clean <- factor(plot_df$Taxa_clean, levels = taxa_sort)
diff_df$Taxa_clean <- factor(diff_df$Taxa_clean, levels = taxa_sort)

# 5. 绘制左图：丰度柱状图 + 显著性字母 ----------------------------------------
p1 <- ggplot(plot_df, aes(x = Mean * 100, y = Taxa_clean, fill = Plant)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7, color = "black", size = 0.2) +
  geom_text(aes(label = Letter), 
            position = position_dodge(width = 0.8), 
            hjust = -0.3, size = 3) +
  scale_fill_manual(values = c("Tree" = "#D73027", "Shrub" = "#FDB863", "Grass" = "#4575B4")) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.2))) +
  labs(x = "Relative Abundance (%)", y = NULL, fill = "Plant Type") +
  theme_minimal(base_size = 10) +
  theme(
    axis.text.y = element_text(face = "italic"),
    panel.grid.major.y = element_blank(),
    legend.position = "top"
  )

# 6. 绘制右图：差异及 95% 置信区间 -------------------------------------------
p2 <- ggplot(diff_df, aes(x = diff, y = Taxa_clean)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0.2, size = 0.5) +
  geom_point(color = "#D73027", size = 2) +
  labs(x = "Max Difference (%)", y = NULL) +
  theme_minimal(base_size = 10) +
  theme(
    axis.text.y = element_blank(),
    panel.grid.major.y = element_blank()
  )

# 7. 组合并添加面板标题 -----------------------------------------------------
combined_plot <- plot_grid(p1, p2, align = "h", rel_widths = c(2.2, 1))
final_plot <- plot_grid(
  ggdraw() + draw_label("Fig. B: Significant Phylum (ANOVA)", fontface = "bold", x = 0, hjust = 0),
  combined_plot,
  ncol = 1, rel_heights = c(0.05, 1)
)
combined_plot
# 8. 保存结果 --------------------------------------------------------------

# 保存高清图片
ggsave("Archaea_Sig_Phylum_Plot.pdf", final_plot, width = 8, height = 9, device = cairo_pdf)
ggsave("Archaea_Sig_Phylum_Plot.png", final_plot, width = 8, height = 9, dpi = 300)

# 保存清洗后的汇总表格
final_table <- merged_df %>%
  select(Taxa, Group, Mean, SD, SE, Letter, Significance) %>%
  arrange(Taxa, factor(Group, levels = group_order))

write.csv(final_table, "Archaea_Phylum_ANOVA_Final_Table.csv", row.names = FALSE)

# 保存显著性字母矩阵 (宽表形式，方便写论文)
letter_matrix <- dcast(final_table, Taxa ~ Group, value.var = "Letter")
write.csv(letter_matrix, "Archaea_Phylum_Significance_Letters.csv", row.names = FALSE)

cat("恭喜！图片和表格已成功保存至当前工作目录。\n")
#Plant Bacteria####
# diff.Phylum Order Genus批量运行代码####
# 加载必要的库
library(dplyr)
library(ggplot2)
library(cowplot)
library(reshape2)
library(microeco) # 假设你使用的是 microeco 包

# ==========================================================================
# 1. 预处理数据 (仅需运行一次)
# ==========================================================================
filtered_data <- clone(mt)
filtered_data$filter_taxa(rel_abund = 0.001, freq = 0.1)
filtered_data$tax_table <- subset(filtered_data$tax_table, Domain == "d__Bacteria")
filtered_data$cal_abund()

# ==========================================================================
# 2. 定义批量分析绘图函数
# ==========================================================================
run_taxa_analysis <- function(dataset, level, group_col = "Plant", group_order = c("Tree", "Shrub", "Grass")) {
  
  cat(paste0("\n正在处理层级: ", level, " ...\n"))
  
  # 1. 差异分析
  # 针对不同层级设置不同的过滤阈值（可选）
  thres <- if(level == "Genus") 0.001 else 0.0000001
  
  t_diff <- trans_diff$new(dataset = dataset, method = "anova", 
                           group = group_col, taxa_level = level, filter_thres = thres)
  
  df_abund <- t_diff$res_abund
  df_diff <- t_diff$res_diff
  
  # 统一列名
  if (group_col %in% colnames(df_abund)) {
    df_abund <- df_abund %>% rename(Group = !!sym(group_col))
  }
  
  # 数据合并
  merged_df <- df_abund %>%
    left_join(df_diff %>% select(Taxa, Group, Letter, Significance), by = c("Taxa", "Group")) %>%
    mutate(Plant = factor(Group, levels = group_order))
  
  # 筛选显著差异物种
  sig_taxa <- merged_df %>%
    group_by(Taxa) %>%
    summarise(n_letters = n_distinct(Letter), .groups = 'drop') %>%
    filter(n_letters > 1) %>%
    pull(Taxa)
  
  if(length(sig_taxa) == 0) {
    cat(paste0("提示: ", level, " 层级下没有发现显著差异物种。\n"))
    return(NULL)
  }
  
  # 清理物种名称前缀 (p__, o__, g__)
  prefix <- paste0(".*", tolower(substr(level, 1, 1)), "__")
  plot_df <- merged_df %>%
    filter(Taxa %in% sig_taxa) %>%
    mutate(Taxa_clean = gsub(prefix, "", Taxa)) %>%
    mutate(Taxa_clean = ifelse(Taxa_clean == "" | is.na(Taxa_clean), "Unclassified", Taxa_clean))
  
  # 计算差异与置信区间
  diff_df <- plot_df %>%
    group_by(Taxa, Taxa_clean) %>%
    summarise(
      max_mean = max(Mean),
      min_mean = min(Mean),
      diff = (max_mean - min_mean) * 100,
      se_pooled = sqrt(mean(SE^2, na.rm = TRUE)) * 100,
      .groups = 'drop'
    ) %>%
    mutate(ci_low = diff - 1.96 * se_pooled, ci_high = diff + 1.96 * se_pooled)
  
  # 排序
  taxa_sort <- diff_df %>% arrange(diff) %>% pull(Taxa_clean)
  plot_df$Taxa_clean <- factor(plot_df$Taxa_clean, levels = taxa_sort)
  diff_df$Taxa_clean <- factor(diff_df$Taxa_clean, levels = taxa_sort)
  
  # 绘图 P1 (柱状图)
  p1 <- ggplot(plot_df, aes(x = Mean * 100, y = Taxa_clean, fill = Plant)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.7, color = "black", size = 0.2) +
    geom_text(aes(label = Letter), position = position_dodge(width = 0.8), hjust = -0.3, size = 3) +
    scale_fill_manual(values = c("Tree" = "#D73027", "Shrub" = "#FDB863", "Grass" = "#4575B4")) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.2))) +
    labs(x = "Relative Abundance (%)", y = NULL, fill = "Plant Type") +
    theme_minimal(base_size = 10) +
    theme(axis.text.y = element_text(face = "italic"), panel.grid.major.y = element_blank(), legend.position = "top")
  
  # 绘图 P2 (差异图)
  p2 <- ggplot(diff_df, aes(x = diff, y = Taxa_clean)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
    geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0.2, size = 0.5) +
    geom_point(color = "#D73027", size = 2) +
    labs(x = "Max Difference (%)", y = NULL) +
    theme_minimal(base_size = 10) +
    theme(axis.text.y = element_blank(), panel.grid.major.y = element_blank())
  
  # 合并并保存
  combined_plot <- plot_grid(p1, p2, align = "h", rel_widths = c(2.2, 1))
  final_plot <- plot_grid(
    ggdraw() + draw_label(paste0("Significant ", level, " (ANOVA)"), fontface = "bold", x = 0, hjust = 0),
    combined_plot, ncol = 1, rel_heights = c(0.05, 1)
  )
  
  # 文件保存路径
  file_name <- paste0("Bacteria_Sig_", level)
  ggsave(paste0(file_name, ".png"), final_plot, width = 8, height = 9, dpi = 300)
  write.csv(merged_df, paste0(file_name, "_Full_Table.csv"), row.names = FALSE)
  
  cat(paste0("完成: ", level, " 结果已保存。\n"))
}

# ==========================================================================
# 3. 执行批量循环
# ==========================================================================
target_levels <- c("Phylum", "Order", "Genus")

lapply(target_levels, function(x) run_taxa_analysis(filtered_data, x))

cat("\n所有层级分析已全部完成！\n")
#Plant Archaea####
# diff.Phylum Order Genus批量运行代码 - 合并版####
# 加载必要的库
library(dplyr)
library(ggplot2)
library(cowplot)
library(reshape2)
library(microeco)

# ==========================================================================
# 1. 预处理数据 (仅需运行一次)
# ==========================================================================
filtered_data <- clone(mt)
filtered_data$filter_taxa(rel_abund = 0.0000001, freq = 0.01)
filtered_data$tax_table <- subset(filtered_data$tax_table, Domain == "d__Archaea")
filtered_data
filtered_data$cal_abund()

# ==========================================================================
# 2. 定义单层级分析函数（返回图形对象）
# ==========================================================================
create_taxa_plot <- function(dataset, level, group_col = "Plant", 
                             group_order = c("Tree", "Shrub", "Grass")) {
  
  cat(paste0("\n正在处理层级: ", level, " ...\n"))
  
  # 1. 差异分析
  thres <- 0.0000001
  
  t_diff <- trans_diff$new(dataset = dataset, method = "anova", 
                           group = group_col, taxa_level = level, filter_thres = thres)
  
  df_abund <- t_diff$res_abund
  df_diff <- t_diff$res_diff
  
  # 统一列名
  if (group_col %in% colnames(df_abund)) {
    df_abund <- df_abund %>% rename(Group = !!sym(group_col))
  }
  
  # 数据合并
  merged_df <- df_abund %>%
    left_join(df_diff %>% select(Taxa, Group, Letter, Significance), 
              by = c("Taxa", "Group")) %>%
    mutate(Plant = factor(Group, levels = group_order))
  
  # 筛选显著差异物种
  sig_taxa <- merged_df %>%
    group_by(Taxa) %>%
    summarise(n_letters = n_distinct(Letter), .groups = 'drop') %>%
    filter(n_letters > 1) %>%
    pull(Taxa)
  
  if(length(sig_taxa) == 0) {
    cat(paste0("提示: ", level, " 层级下没有发现显著差异物种。\n"))
    return(NULL)
  }
  
  # 清理物种名称前缀
  prefix <- paste0(".*", tolower(substr(level, 1, 1)), "__")
  plot_df <- merged_df %>%
    filter(Taxa %in% sig_taxa) %>%
    mutate(Taxa_clean = gsub(prefix, "", Taxa)) %>%
    mutate(Taxa_clean = ifelse(Taxa_clean == "" | is.na(Taxa_clean), 
                               "Unclassified", Taxa_clean))
  
  # 计算差异与置信区间
  diff_df <- plot_df %>%
    group_by(Taxa, Taxa_clean) %>%
    summarise(
      max_mean = max(Mean),
      min_mean = min(Mean),
      diff = (max_mean - min_mean) * 100,
      se_pooled = sqrt(mean(SE^2, na.rm = TRUE)) * 100,
      .groups = 'drop'
    ) %>%
    mutate(ci_low = diff - 1.96 * se_pooled, 
           ci_high = diff + 1.96 * se_pooled)
  
  # 排序
  taxa_sort <- diff_df %>% arrange(diff) %>% pull(Taxa_clean)
  plot_df$Taxa_clean <- factor(plot_df$Taxa_clean, levels = taxa_sort)
  diff_df$Taxa_clean <- factor(diff_df$Taxa_clean, levels = taxa_sort)
  
  # 绘图 P1 (柱状图) - 缩小字体
  p1 <- ggplot(plot_df, aes(x = Mean * 100, y = Taxa_clean, fill = Plant)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.7, 
             color = "black", size = 0.15) +
    geom_text(aes(label = Letter), position = position_dodge(width = 0.8), 
              hjust = -0.3, size = 2) +
    scale_fill_manual(values = c("Tree" = "#D73027", "Shrub" = "#FDB863", 
                                 "Grass" = "#4575B4")) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.2))) +
    labs(x = "Relative Abundance (%)", y = NULL, fill = "Plant Type") +
    theme_minimal(base_size = 7) +
    theme(axis.text.y = element_text(face = "italic", size = 6), 
          panel.grid.major.y = element_blank(), 
          legend.position = "none",
          axis.title.x = element_text(size = 7),
          plot.margin = margin(2, 2, 2, 2))
  
  # 绘图 P2 (差异图) - 缩小字体
  p2 <- ggplot(diff_df, aes(x = diff, y = Taxa_clean)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", size = 0.3) +
    geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), 
                   height = 0.2, size = 0.3) +
    geom_point(color = "#D73027", size = 1.5) +
    labs(x = "Max Diff. (%)", y = NULL) +
    theme_minimal(base_size = 7) +
    theme(axis.text.y = element_blank(), 
          panel.grid.major.y = element_blank(),
          axis.title.x = element_text(size = 7),
          plot.margin = margin(2, 2, 2, 2))
  
  # 合并图形
  combined_plot <- plot_grid(p1, p2, align = "h", rel_widths = c(2.2, 1))
  final_plot <- plot_grid(
    ggdraw() + draw_label(level, fontface = "bold", x = 0, hjust = 0, size = 9),
    combined_plot, ncol = 1, rel_heights = c(0.08, 1)
  )
  
  # 保存单独的数据表
  write.csv(merged_df, paste0("Archaea_Sig_", level, "_Table.csv"), row.names = FALSE)
  
  cat(paste0("完成: ", level, "\n"))
  
  return(final_plot)
}

# ==========================================================================
# 3. 批量生成并合并所有图形
# ==========================================================================
target_levels <- c("Phylum", "Order", "Genus")

# 生成所有图形
plot_list <- lapply(target_levels, function(x) {
  create_taxa_plot(filtered_data, x)
})

# 移除NULL值（如果某个层级没有显著差异）
plot_list <- Filter(Negate(is.null), plot_list)

if(length(plot_list) > 0) {
  
  # 创建图例（单独制作一次）
  legend_data <- data.frame(
    Plant = factor(c("Tree", "Shrub", "Grass"), 
                   levels = c("Tree", "Shrub", "Grass")),
    value = 1
  )
  
  legend_plot <- ggplot(legend_data, aes(x = value, y = Plant, fill = Plant)) +
    geom_col() +
    scale_fill_manual(values = c("Tree" = "#D73027", "Shrub" = "#FDB863", 
                                 "Grass" = "#4575B4")) +
    theme_void() +
    theme(legend.position = "top",
          legend.title = element_text(size = 8, face = "bold"),
          legend.text = element_text(size = 7),
          legend.key.size = unit(0.4, "cm"))
  
  legend <- get_legend(legend_plot)
  
  # 合并所有图形（纵向排列）
  combined_all <- plot_grid(
    legend,
    plotlist = plot_list,
    ncol = 1,
    rel_heights = c(0.08, rep(1, length(plot_list)))
  )
  
  # 添加总标题
  final_combined <- plot_grid(
    ggdraw() + draw_label("Significant Archaea Taxa (ANOVA)", 
                          fontface = "bold", size = 10, x = 0, hjust = 0),
    combined_all,
    ncol = 1,
    rel_heights = c(0.04, 1)
  )
  
  # A5纸尺寸：148mm x 210mm (横向使用: 210mm x 148mm)
  # 转换为英寸：210/25.4 x 148/25.4 ≈ 8.27 x 5.83 inches
  
  # 保存为 PDF (A5横向)
  ggsave("Archaea_All_Levels_Combined_A5.pdf", final_combined, 
         width = 210, height = 148, units = "mm", device = "pdf")
  cat("\n✓ PDF 已保存: Archaea_All_Levels_Combined_A5.pdf (A5横向)\n")
  
  # 保存为 PNG (高分辨率)
  ggsave("Archaea_All_Levels_Combined_A5.png", final_combined, 
         width = 210, height = 148, units = "mm", dpi = 300)
  cat("✓ PNG 已保存: Archaea_All_Levels_Combined_A5.png\n")
  
  cat("\n所有层级分析已全部完成并合并到一张A5纸上！\n")
  cat("已生成文件:\n")
  cat("  - Archaea_All_Levels_Combined_A5.pdf (A5横向，矢量图)\n")
  cat("  - Archaea_All_Levels_Combined_A5.png (A5横向，300 DPI)\n")
  cat("  - 各层级CSV数据表\n")
  
} else {
  cat("\n警告：所有层级均未发现显著差异物种。\n")
}
#Risk Bacteria####
# diff.Phylum Order Genus批量运行代码####
# 加载必要的库
library(dplyr)
library(ggplot2)
library(cowplot)
library(reshape2)
library(microeco) # 假设你使用的是 microeco 包

# ==========================================================================
# 1. 预处理数据 (仅需运行一次)
# ==========================================================================
filtered_data <- clone(mt)
filtered_data$filter_taxa(rel_abund = 0.001, freq = 0.1)
filtered_data$tax_table <- subset(filtered_data$tax_table, Domain == "d__Bacteria")
filtered_data$cal_abund()

# ==========================================================================
# 2. 定义批量分析绘图函数
# ==========================================================================
run_taxa_analysis <- function(dataset, level, group_col = "Risk1", group_order = c("1.Low.risk", "2.Moderate.risk", "3.High.risk")) {
  
  cat(paste0("\n正在处理层级: ", level, " ...\n"))
  
  # 1. 差异分析
  # 针对不同层级设置不同的过滤阈值（可选）
  thres <- if(level == "Genus") 0.001 else 0.0000001
  
  t_diff <- trans_diff$new(dataset = dataset, method = "anova", 
                           group = group_col, taxa_level = level, filter_thres = thres)
  
  df_abund <- t_diff$res_abund
  df_diff <- t_diff$res_diff
  
  # 统一列名
  if (group_col %in% colnames(df_abund)) {
    df_abund <- df_abund %>% rename(Group = !!sym(group_col))
  }
  
  # 数据合并
  merged_df <- df_abund %>%
    left_join(df_diff %>% select(Taxa, Group, Letter, Significance), by = c("Taxa", "Group")) %>%
    mutate(Risk1 = factor(Group, levels = group_order))
  
  # 筛选显著差异物种
  sig_taxa <- merged_df %>%
    group_by(Taxa) %>%
    summarise(n_letters = n_distinct(Letter), .groups = 'drop') %>%
    filter(n_letters > 1) %>%
    pull(Taxa)
  
  if(length(sig_taxa) == 0) {
    cat(paste0("提示: ", level, " 层级下没有发现显著差异物种。\n"))
    return(NULL)
  }
  
  # 清理物种名称前缀 (p__, o__, g__)
  prefix <- paste0(".*", tolower(substr(level, 1, 1)), "__")
  plot_df <- merged_df %>%
    filter(Taxa %in% sig_taxa) %>%
    mutate(Taxa_clean = gsub(prefix, "", Taxa)) %>%
    mutate(Taxa_clean = ifelse(Taxa_clean == "" | is.na(Taxa_clean), "Unclassified", Taxa_clean))
  
  # 计算差异与置信区间
  diff_df <- plot_df %>%
    group_by(Taxa, Taxa_clean) %>%
    summarise(
      max_mean = max(Mean),
      min_mean = min(Mean),
      diff = (max_mean - min_mean) * 100,
      se_pooled = sqrt(mean(SE^2, na.rm = TRUE)) * 100,
      .groups = 'drop'
    ) %>%
    mutate(ci_low = diff - 1.96 * se_pooled, ci_high = diff + 1.96 * se_pooled)
  
  # 排序
  taxa_sort <- diff_df %>% arrange(diff) %>% pull(Taxa_clean)
  plot_df$Taxa_clean <- factor(plot_df$Taxa_clean, levels = taxa_sort)
  diff_df$Taxa_clean <- factor(diff_df$Taxa_clean, levels = taxa_sort)
  
  # 绘图 P1 (柱状图)
  p1 <- ggplot(plot_df, aes(x = Mean * 100, y = Taxa_clean, fill = Risk1)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.7, color = "black", size = 0.2) +
    geom_text(aes(label = Letter), position = position_dodge(width = 0.8), hjust = -0.3, size = 3) +
    scale_fill_manual(values = c("3.High.risk" = "#D73027", "2.Moderate.risk" = "#FDB863", "1.Low.risk" = "#4575B4")) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.2))) +
    labs(x = "Relative Abundance (%)", y = NULL, fill = "Risk1 Type") +
    theme_minimal(base_size = 10) +
    theme(axis.text.y = element_text(face = "italic"), panel.grid.major.y = element_blank(), legend.position = "top")
  
  # 绘图 P2 (差异图)
  p2 <- ggplot(diff_df, aes(x = diff, y = Taxa_clean)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
    geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0.2, size = 0.5) +
    geom_point(color = "#D73027", size = 2) +
    labs(x = "Max Difference (%)", y = NULL) +
    theme_minimal(base_size = 10) +
    theme(axis.text.y = element_blank(), panel.grid.major.y = element_blank())
  
  # 合并并保存
  combined_plot <- plot_grid(p1, p2, align = "h", rel_widths = c(2.2, 1))
  final_plot <- plot_grid(
    ggdraw() + draw_label(paste0("Significant ", level, " (ANOVA)"), fontface = "bold", x = 0, hjust = 0),
    combined_plot, ncol = 1, rel_heights = c(0.05, 1)
  )
  
  # 文件保存路径
  file_name <- paste0("Bacteria_Sig_", level)
  ggsave(paste0(file_name, ".png"), final_plot, width = 8, height = 9, dpi = 300)
  write.csv(merged_df, paste0(file_name, "_Full_Table.csv"), row.names = FALSE)
  
  cat(paste0("完成: ", level, " 结果已保存。\n"))
}

# ==========================================================================
# 3. 执行批量循环
# ==========================================================================
target_levels <- c("Phylum", "Order", "Genus")

lapply(target_levels, function(x) run_taxa_analysis(filtered_data, x))

cat("\n所有层级分析已全部完成！\n")
#Risk Archaea####
# diff.Phylum Order Genus批量运行代码 - 合并版####
# 查看 sample_table 的列名
colnames(filtered_data$sample_table)
# 加载必要的库
library(dplyr)
library(ggplot2)
library(cowplot)
library(reshape2)
library(microeco)

# ==========================================================================
# 1. 预处理数据 (仅需运行一次)
# ==========================================================================
filtered_data <- clone(mt)
filtered_data$filter_taxa(rel_abund = 0.0000001, freq = 0.01)
filtered_data$tax_table <- subset(filtered_data$tax_table, Domain == "d__Archaea")
filtered_data
filtered_data$cal_abund()

# ==========================================================================
# 2. 定义单层级分析函数（返回图形对象）
# ==========================================================================
create_taxa_plot <- function(dataset, level, group_col = "Risk1", 
                             group_order = c("1.Low.risk", "2.Moderate.risk", "3.High.risk")) {
  
  cat(paste0("\n正在处理层级: ", level, " ...\n"))
  
  # 1. 差异分析
  thres <- 0.0000001
  
  t_diff <- trans_diff$new(dataset = dataset, method = "anova", 
                           group = group_col, taxa_level = level, filter_thres = thres)
  
  df_abund <- t_diff$res_abund
  df_diff <- t_diff$res_diff
  
  # 统一列名
  if (group_col %in% colnames(df_abund)) {
    df_abund <- df_abund %>% rename(Group = !!sym(group_col))
  }
  
  # 数据合并
  merged_df <- df_abund %>%
    left_join(df_diff %>% select(Taxa, Group, Letter, Significance), 
              by = c("Taxa", "Group")) %>%
    mutate(Risk1 = factor(Group, levels = group_order))
  
  # 筛选显著差异物种
  sig_taxa <- merged_df %>%
    group_by(Taxa) %>%
    summarise(n_letters = n_distinct(Letter), .groups = 'drop') %>%
    filter(n_letters > 1) %>%
    pull(Taxa)
  
  if(length(sig_taxa) == 0) {
    cat(paste0("提示: ", level, " 层级下没有发现显著差异物种。\n"))
    return(NULL)
  }
  
  # 清理物种名称前缀
  prefix <- paste0(".*", tolower(substr(level, 1, 1)), "__")
  plot_df <- merged_df %>%
    filter(Taxa %in% sig_taxa) %>%
    mutate(Taxa_clean = gsub(prefix, "", Taxa)) %>%
    mutate(Taxa_clean = ifelse(Taxa_clean == "" | is.na(Taxa_clean), 
                               "Unclassified", Taxa_clean))
  
  # 计算差异与置信区间
  diff_df <- plot_df %>%
    group_by(Taxa, Taxa_clean) %>%
    summarise(
      max_mean = max(Mean),
      min_mean = min(Mean),
      diff = (max_mean - min_mean) * 100,
      se_pooled = sqrt(mean(SE^2, na.rm = TRUE)) * 100,
      .groups = 'drop'
    ) %>%
    mutate(ci_low = diff - 1.96 * se_pooled, 
           ci_high = diff + 1.96 * se_pooled)
  
  # 排序
  taxa_sort <- diff_df %>% arrange(diff) %>% pull(Taxa_clean)
  plot_df$Taxa_clean <- factor(plot_df$Taxa_clean, levels = taxa_sort)
  diff_df$Taxa_clean <- factor(diff_df$Taxa_clean, levels = taxa_sort)
  
  # 绘图 P1 (柱状图) - 缩小字体
  p1 <- ggplot(plot_df, aes(x = Mean * 100, y = Taxa_clean, fill = Risk1)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.7, 
             color = "black", size = 0.15) +
    geom_text(aes(label = Letter), position = position_dodge(width = 0.8), 
              hjust = -0.3, size = 2) +
    scale_fill_manual(values = c("3.High.risk" = "#D73027", 
                                 "2.Moderate.risk" = "#FDB863", 
                                 "1.Low.risk" = "#4575B4")) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.2))) +
    labs(x = "Relative Abundance (%)", y = NULL, fill = "Risk1 Type") +
    theme_minimal(base_size = 7) +
    theme(axis.text.y = element_text(face = "italic", size = 6), 
          panel.grid.major.y = element_blank(), 
          legend.position = "none",
          axis.title.x = element_text(size = 7),
          plot.margin = margin(2, 2, 2, 2))
  
  # 绘图 P2 (差异图) - 缩小字体
  p2 <- ggplot(diff_df, aes(x = diff, y = Taxa_clean)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", size = 0.3) +
    geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), 
                   height = 0.2, size = 0.3) +
    geom_point(color = "#D73027", size = 1.5) +
    labs(x = "Max Diff. (%)", y = NULL) +
    theme_minimal(base_size = 7) +
    theme(axis.text.y = element_blank(), 
          panel.grid.major.y = element_blank(),
          axis.title.x = element_text(size = 7),
          plot.margin = margin(2, 2, 2, 2))
  
  # 合并图形
  combined_plot <- plot_grid(p1, p2, align = "h", rel_widths = c(2.2, 1))
  final_plot <- plot_grid(
    ggdraw() + draw_label(level, fontface = "bold", x = 0, hjust = 0, size = 9),
    combined_plot, ncol = 1, rel_heights = c(0.08, 1)
  )
  
  # 保存单独的数据表
  write.csv(merged_df, paste0("Archaea_Sig_", level, "_Table.csv"), row.names = FALSE)
  
  cat(paste0("完成: ", level, "\n"))
  
  return(final_plot)
}

# ==========================================================================
# 3. 批量生成并合并所有图形
# ==========================================================================
target_levels <- c("Phylum", "Order", "Genus")

# 生成所有图形
plot_list <- lapply(target_levels, function(x) {
  create_taxa_plot(filtered_data, x)
})

# 移除NULL值（如果某个层级没有显著差异）
plot_list <- Filter(Negate(is.null), plot_list)

if(length(plot_list) > 0) {
  
  # 创建图例（单独制作一次）
  legend_data <- data.frame(
    Risk1 = factor(c("1.Low.risk", "2.Moderate.risk", "3.High.risk"), 
                   levels = c("1.Low.risk", "2.Moderate.risk", "3.High.risk")),
    value = 1
  )
  
  legend_plot <- ggplot(legend_data, aes(x = value, y = Risk1, fill = Risk1)) +
    geom_col() +
    scale_fill_manual(values = c("1.Low.risk" = "#4575B4",
                                 "2.Moderate.risk" = "#FDB863",
                                 "3.High.risk" = "#D73027"
                                 )) +
    theme_void() +
    theme(legend.position = "top",
          legend.title = element_text(size = 8, face = "bold"),
          legend.text = element_text(size = 7),
          legend.key.size = unit(0.4, "cm"))
  
  legend <- get_legend(legend_plot)
  
  # 合并所有图形（纵向排列）
  combined_all <- plot_grid(
    legend,
    plotlist = plot_list,
    ncol = 1,
    rel_heights = c(0.08, rep(1, length(plot_list)))
  )
  
  # 添加总标题
  final_combined <- plot_grid(
    ggdraw() + draw_label("Significant Archaea Taxa (ANOVA)", 
                          fontface = "bold", size = 10, x = 0, hjust = 0),
    combined_all,
    ncol = 1,
    rel_heights = c(0.04, 1)
  )
  
  # A5纸尺寸：148mm x 210mm (横向使用: 210mm x 148mm)
  # 转换为英寸：210/25.4 x 148/25.4 ≈ 8.27 x 5.83 inches
  
  # 保存为 PDF (A5横向)
  ggsave("Archaea_All_Levels_Combined_A5.pdf", final_combined, 
         width = 210, height = 148, units = "mm", device = "pdf")
  cat("\n✓ PDF 已保存: Archaea_All_Levels_Combined_A5.pdf (A5横向)\n")
  
  # 保存为 PNG (高分辨率)
  ggsave("Archaea_All_Levels_Combined_A5.png", final_combined, 
         width = 210, height = 148, units = "mm", dpi = 300)
  cat("✓ PNG 已保存: Archaea_All_Levels_Combined_A5.png\n")
  
  cat("\n所有层级分析已全部完成并合并到一张A5纸上！\n")
  cat("已生成文件:\n")
  cat("  - Archaea_All_Levels_Combined_A5.pdf (A5横向，矢量图)\n")
  cat("  - Archaea_All_Levels_Combined_A5.png (A5横向，300 DPI)\n")
  cat("  - 各层级CSV数据表\n")
  
} else {
  cat("\n警告：所有层级均未发现显著差异物种。\n")
}

# figure4 diff Phylum Order Genus level Plant Risk Bacteria Archaea=========
# ============================================================
# 微生物差异分析批量脚本（植物类型 & 风险等级 × 细菌 & 古菌）
# 输出：4个合并PDF（A5横向）+ 各层级CSV数据表
# ============================================================
library(dplyr)
library(ggplot2)
library(cowplot)
library(reshape2)
library(microeco)

# ============================================================
# 通用绘图函数（支持任意分组变量）
# ============================================================
create_taxa_plot <- function(dataset, level,
                             group_col,
                             group_order,
                             fill_colors) {
  
  cat(paste0("\n  正在处理层级: ", level, " ...\n"))
  
  thres <- 0.0000001
  
  t_diff <- trans_diff$new(dataset  = dataset,
                           method   = "anova",
                           group    = group_col,
                           taxa_level = level,
                           filter_thres = thres)
  
  df_abund <- t_diff$res_abund
  df_diff  <- t_diff$res_diff
  
  # 统一分组列名
  if (group_col %in% colnames(df_abund)) {
    df_abund <- df_abund %>% rename(Group = !!sym(group_col))
  }
  
  # 数据合并
  merged_df <- df_abund %>%
    left_join(df_diff %>% select(Taxa, Group, Letter, Significance),
              by = c("Taxa", "Group")) %>%
    mutate(Group = factor(Group, levels = group_order))
  
  # 筛选显著差异类群
  sig_taxa <- merged_df %>%
    group_by(Taxa) %>%
    summarise(n_letters = n_distinct(Letter), .groups = "drop") %>%
    filter(n_letters > 1) %>%
    pull(Taxa)
  
  if (length(sig_taxa) == 0) {
    cat(paste0("  提示: ", level, " 层级下没有发现显著差异类群。\n"))
    return(list(plot = NULL, data = merged_df))
  }
  
  # 清理物种名称前缀（p__, o__, g__ 等）
  prefix <- paste0(".*", tolower(substr(level, 1, 1)), "__")
  plot_df <- merged_df %>%
    filter(Taxa %in% sig_taxa) %>%
    mutate(Taxa_clean = gsub(prefix, "", Taxa),
           Taxa_clean = ifelse(Taxa_clean == "" | is.na(Taxa_clean),
                               "Unclassified", Taxa_clean))
  
  # 计算最大差异与置信区间
  diff_df <- plot_df %>%
    group_by(Taxa, Taxa_clean) %>%
    summarise(
      max_mean  = max(Mean),
      min_mean  = min(Mean),
      diff      = (max_mean - min_mean) * 100,
      se_pooled = sqrt(mean(SE^2, na.rm = TRUE)) * 100,
      .groups   = "drop"
    ) %>%
    mutate(ci_low  = diff - 1.96 * se_pooled,
           ci_high = diff + 1.96 * se_pooled)
  
  # 按差异值排序
  taxa_sort        <- diff_df %>% arrange(diff) %>% pull(Taxa_clean)
  plot_df$Taxa_clean  <- factor(plot_df$Taxa_clean,  levels = taxa_sort)
  diff_df$Taxa_clean  <- factor(diff_df$Taxa_clean,  levels = taxa_sort)
  
  # ---- P1：相对丰度柱状图 ----
  p1 <- ggplot(plot_df,
               aes(x = Mean * 100, y = Taxa_clean, fill = Group)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.7,
             color = "black", size = 0.15) +
    geom_text(aes(label = Letter),
              position = position_dodge(width = 0.8),
              hjust = -0.3, size = 2) +
    scale_fill_manual(values = fill_colors) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.2))) +
    labs(x = "Relative Abundance (%)", y = NULL) +
    theme_minimal(base_size = 7) +
    theme(axis.text.y      = element_text(face = "italic", size = 6),
          panel.grid.major.y = element_blank(),
          legend.position  = "none",
          axis.title.x     = element_text(size = 7),
          plot.margin      = margin(2, 2, 2, 2))
  
  # ---- P2：最大差异点图 ----
  p2 <- ggplot(diff_df, aes(x = diff, y = Taxa_clean)) +
    geom_vline(xintercept = 0, linetype = "dashed",
               color = "gray50", size = 0.3) +
    geom_errorbarh(aes(xmin = ci_low, xmax = ci_high),
                   height = 0.2, size = 0.3) +
    geom_point(color = "#D73027", size = 1.5) +
    labs(x = "Max Diff. (%)", y = NULL) +
    theme_minimal(base_size = 7) +
    theme(axis.text.y        = element_blank(),
          panel.grid.major.y = element_blank(),
          axis.title.x       = element_text(size = 7),
          plot.margin        = margin(2, 2, 2, 2))
  
  # ---- 合并 P1 + P2 + 层级标题 ----
  combined <- plot_grid(p1, p2, align = "h", rel_widths = c(2.2, 1))
  final_plot <- plot_grid(
    ggdraw() + draw_label(level, fontface = "bold",
                          x = 0, hjust = 0, size = 9),
    combined,
    ncol = 1,
    rel_heights = c(0.08, 1)
  )
  
  cat(paste0("  完成: ", level, "\n"))
  return(list(plot = final_plot, data = merged_df))
}

# ============================================================
# 批量运行 + 合并保存为 PDF 的主函数
# ============================================================
run_analysis <- function(domain,         # "Bacteria" 或 "Archaea"
                         group_col,      # "Plant" 或 "Risk1"
                         group_order,    # 分组顺序向量
                         fill_colors,    # 颜色命名向量
                         rel_abund_thres = 0.0000001,
                         freq_thres      = 0.01,
                         target_levels   = c("Phylum", "Order")) {
  
  cat(paste0("\n", strrep("=", 60), "\n"))
  cat(paste0("开始分析: ", domain, " | 分组: ", group_col, "\n"))
  cat(paste0(strrep("=", 60), "\n"))
  
  # ------ 1. 数据预处理 ------
  fd <- clone(mt)
  fd$filter_taxa(rel_abund = rel_abund_thres, freq = freq_thres)
  fd$tax_table <- subset(fd$tax_table,
                         Domain == paste0("d__", domain))
  fd$cal_abund()
  
  # ------ 2. 逐层级分析 ------
  results    <- lapply(target_levels,
                       function(lv) create_taxa_plot(fd, lv,
                                                     group_col,
                                                     group_order,
                                                     fill_colors))
  names(results) <- target_levels
  
  # 保存各层级 CSV
  prefix_name <- paste0(domain, "_", group_col)
  for (lv in target_levels) {
    write.csv(results[[lv]]$data,
              paste0(prefix_name, "_Sig_", lv, "_Table.csv"),
              row.names = FALSE)
  }
  
  # ------ 3. 收集非 NULL 图形 ------
  plot_list <- Filter(Negate(is.null),
                      lapply(results, function(r) r$plot))
  
  if (length(plot_list) == 0) {
    cat("\n警告：所有层级均未发现显著差异类群，跳过PDF输出。\n")
    return(invisible(NULL))
  }
  
  # ------ 4. 生成共享图例 ------
  legend_df <- data.frame(
    Group = factor(group_order, levels = group_order),
    value = 1
  )
  legend_plot <- ggplot(legend_df,
                        aes(x = value, y = Group, fill = Group)) +
    geom_col() +
    scale_fill_manual(values = fill_colors,
                      name   = group_col) +
    theme_void() +
    theme(legend.position  = "top",
          legend.title     = element_text(size = 8, face = "bold"),
          legend.text      = element_text(size = 7),
          legend.key.size  = unit(0.4, "cm"))
  legend <- get_legend(legend_plot)
  
  # ------ 5. 合并图形 ------
  combined_all <- plot_grid(
    legend,
    plotlist    = plot_list,
    ncol        = 1,
    rel_heights = c(0.08, rep(1, length(plot_list)))
  )
  
  title_label <- paste0("Significant ", domain,
                        " Taxa (ANOVA) — by ", group_col)
  final_combined <- plot_grid(
    ggdraw() + draw_label(title_label, fontface = "bold",
                          size = 10, x = 0, hjust = 0),
    combined_all,
    ncol        = 1,
    rel_heights = c(0.04, 1)
  )
  
  # ------ 6. 保存 PDF（A5 横向）------
  pdf_name <- paste0(prefix_name, "_All_Levels_A5.pdf")
  ggsave(pdf_name, final_combined,
         width  = 210, height = 148, units = "mm",
         device = "pdf")
  
  cat(paste0("\n✓ PDF 已保存: ", pdf_name, "（A5横向）\n"))
  cat(paste0("✓ CSV 已保存: ", length(target_levels), " 个层级数据表\n"))
  
  return(invisible(final_combined))
}

# ============================================================
# 执行四组分析
# ============================================================

# ---- 1. Plant × Bacteria ----
run_analysis(
  domain          = "Bacteria",
  group_col       = "Plant",
  group_order     = c("Tree", "Shrub", "Grass"),
  fill_colors     = c("Tree" = "#9370DB",
                      "Shrub" = "#FF8C00", 
                      "Grass" = "#32CD32" ),
  rel_abund_thres = 0.001,
  freq_thres      = 0.1
)

# ---- 2. Plant × Archaea ----
run_analysis(
  domain          = "Archaea",
  group_col       = "Plant",
  group_order     = c("Tree", "Shrub", "Grass"),
  fill_colors     = c("Tree" = "#9370DB",
                      "Shrub" = "#FF8C00", 
                      "Grass" = "#32CD32" ),
  rel_abund_thres = 0.0000001,
  freq_thres      = 0.01
)

# ---- 3. Risk × Bacteria ----
run_analysis(
  domain          = "Bacteria",
  group_col       = "Risk1",
  group_order     = c("1.Low.risk", "2.Moderate.risk", "3.High.risk"),
  fill_colors     = c("1.Low.risk"      = "#32CD32",
                      "2.Moderate.risk" = "#FF8C00",
                      "3.High.risk"     = "#9370DB"),
  rel_abund_thres = 0.001,
  freq_thres      = 0.1
)

# ---- 4. Risk × Archaea ----
run_analysis(
  domain          = "Archaea",
  group_col       = "Risk1",
  group_order     = c("1.Low.risk", "2.Moderate.risk", "3.High.risk"),
  fill_colors     = c("1.Low.risk"      = "#32CD32",
                      "2.Moderate.risk" = "#FF8C00",
                      "3.High.risk"     = "#9370DB"),
  rel_abund_thres = 0.0000001,
  freq_thres      = 0.01
)

cat("\n", strrep("=", 60), "\n")
cat("✓ 全部分析完成！共生成 4 个 PDF 文件：\n")
cat("  - Bacteria_Plant_All_Levels_A5.pdf\n")
cat("  - Archaea_Plant_All_Levels_A5.pdf\n")
cat("  - Bacteria_Risk1_All_Levels_A5.pdf\n")
cat("  - Archaea_Risk1_All_Levels_A5.pdf\n")
cat(strrep("=", 60), "\n")


#Figure 4 增加方框和横纵坐标轴刻度，变换颜色，返回原来字体，保持字号11，max.diff 改为当前比较组中最高的颜色#####
#复合路径轮廓改为可修改的单词#
#拼列：图例 + Bacteria + Archaea 纵向堆叠
#Bacteria 占约 2/3 高度，Archaea 占约 1/3
# 微生物差异分析 — 单张A4纵向 PDF
# 布局：左列 Plant | 右列 Risk1
#        上区 Bacteria (Phylum / Order 各 Top15)
#        下区 Archaea  (Phylum / Order 各 Top15)
# ============================================================
library(dplyr)
library(ggplot2)
library(cowplot)
library(microeco)

# ============================================================
# 0. 全局参数（统一修改入口）
# ============================================================
FONT_SIZE   <- 11      # 基础字号
TOP_N       <- 15      # 每层级最多展示 taxa 数
LEVELS      <- c("Phylum", "Order")

PLANT_ORDER  <- c("Tree", "Shrub", "Grass")
PLANT_COLORS <- c("Tree"  = "#9370DB",
                  "Shrub" = "#FF8C00",
                  "Grass" = "#32CD32")

RISK_ORDER   <- c("1.Low.risk", "2.Moderate.risk", "3.High.risk")
RISK_COLORS  <- c("1.Low.risk"      = "#32CD32",
                  "2.Moderate.risk" = "#FF8C00",
                  "3.High.risk"     = "#9370DB")

# ============================================================
# 1. 公共 ggplot theme（方框 + 刻度 + 字号）
# ============================================================
base_theme <- function(base_size = FONT_SIZE) {
  theme_classic(base_size = base_size) +
    theme(
      panel.border       = element_rect(color = "black", fill = NA,
                                        linewidth = 0.5),
      axis.ticks         = element_line(linewidth = 0.3),
      axis.ticks.length  = unit(0.12, "cm"),
      panel.grid         = element_blank(),
      plot.margin        = margin(3, 4, 3, 4)
    )
}

# ============================================================
# 2. 单层级绘图函数（返回 cowplot 复合图）
# ============================================================
create_taxa_plot <- function(dataset, level,
                             group_col,
                             group_order,
                             fill_colors,
                             top_n = TOP_N) {
  
  cat(paste0("    [", level, "] "))
  
  # ---- ANOVA 差异分析 ----
  t_diff <- trans_diff$new(
    dataset      = dataset,
    method       = "anova",
    group        = group_col,
    taxa_level   = level,
    filter_thres = 1e-7
  )
  
  df_abund <- t_diff$res_abund
  df_diff  <- t_diff$res_diff
  
  # 统一列名
  if (group_col %in% colnames(df_abund)) {
    df_abund <- df_abund %>% rename(Group = !!sym(group_col))
  }
  
  merged_df <- df_abund %>%
    left_join(df_diff %>% select(Taxa, Group, Letter, Significance),
              by = c("Taxa", "Group")) %>%
    mutate(Group = factor(Group, levels = group_order))
  
  # ---- 筛选显著差异类群 ----
  sig_taxa <- merged_df %>%
    group_by(Taxa) %>%
    summarise(n_letters = n_distinct(Letter), .groups = "drop") %>%
    filter(n_letters > 1) %>%
    pull(Taxa)
  
  if (length(sig_taxa) == 0) {
    cat("无显著差异类群\n")
    return(NULL)
  }
  
  # ---- 计算 Max Diff，保留 Top N ----
  diff_base <- merged_df %>%
    filter(Taxa %in% sig_taxa) %>%
    group_by(Taxa) %>%
    summarise(
      max_mean  = max(Mean),
      min_mean  = min(Mean),
      diff      = (max_mean - min_mean) * 100,
      se_pooled = sqrt(mean(SE^2, na.rm = TRUE)) * 100,
      .groups   = "drop"
    ) %>%
    arrange(desc(diff)) %>%
    slice_head(n = top_n)   # ← Top N
  
  sig_taxa_top <- diff_base$Taxa
  
  # ---- 清理物种名前缀（p__, o__, g__ …）----
  prefix <- paste0(".*", tolower(substr(level, 1, 1)), "__")
  clean_name <- function(x) {
    x <- gsub(prefix, "", x)
    ifelse(x == "" | is.na(x), "Unclassified", x)
  }
  
  plot_df <- merged_df %>%
    filter(Taxa %in% sig_taxa_top) %>%
    mutate(Taxa_clean = clean_name(Taxa))
  
  diff_df <- diff_base %>%
    mutate(
      Taxa_clean = clean_name(Taxa),
      ci_low     = diff - 1.96 * se_pooled,
      ci_high    = diff + 1.96 * se_pooled
    )
  
  # ---- Max Diff 点颜色 = 丰度最高组 ----
  max_grp_df <- plot_df %>%
    group_by(Taxa, Taxa_clean) %>%
    slice_max(Mean, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    select(Taxa_clean, MaxGroup = Group)
  
  diff_df <- diff_df %>%
    left_join(max_grp_df, by = "Taxa_clean")
  
  # ---- 排序（升序 diff，y 轴从小到大）----
  taxa_order          <- diff_df %>% arrange(diff) %>% pull(Taxa_clean)
  plot_df$Taxa_clean  <- factor(plot_df$Taxa_clean, levels = taxa_order)
  diff_df$Taxa_clean  <- factor(diff_df$Taxa_clean, levels = taxa_order)
  
  cat(paste0(nrow(diff_df), " taxa\n"))
  
  # ---- P1：相对丰度柱状图 ----
  p1 <- ggplot(plot_df,
               aes(x = Mean * 100, y = Taxa_clean, fill = Group)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.7,
             color = "black", linewidth = 0.15) +
    geom_text(aes(label = Letter),
              position = position_dodge(width = 0.8),
              hjust = -0.2, size = 2.5) +
    scale_fill_manual(values = fill_colors) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.25))) +
    labs(x = "Relative Abundance (%)", y = NULL) +
    base_theme() +
    theme(
      axis.text.y     = element_text(face = "italic", size = FONT_SIZE - 2),
      legend.position = "none",
      axis.title.x    = element_text(size = FONT_SIZE)
    )
  
  # ---- P2：Max Diff 点图（颜色 = 丰度最高组）----
  p2 <- ggplot(diff_df, aes(x = diff, y = Taxa_clean)) +
    geom_vline(xintercept = 0, linetype = "dashed",
               color = "gray50", linewidth = 0.3) +
    geom_errorbarh(aes(xmin = ci_low, xmax = ci_high),
                   height = 0.25, linewidth = 0.3, color = "gray30") +
    geom_point(aes(color = MaxGroup), size = 2) +
    scale_color_manual(values = fill_colors, guide = "none") +
    labs(x = "Max Diff. (%)", y = NULL) +
    base_theme() +
    theme(
      axis.text.y  = element_blank(),
      axis.ticks.y = element_blank(),
      axis.line.y  = element_blank(),
      axis.title.x = element_text(size = FONT_SIZE)
    )
  
  # ---- 合并 P1 + P2，加层级小标题 ----
  row_plot <- plot_grid(p1, p2, align = "h",
                        rel_widths = c(2.2, 1))
  
  plot_grid(
    ggdraw() + draw_label(level, fontface = "bold",
                          x = 0.01, hjust = 0,
                          size = FONT_SIZE + 1),
    row_plot,
    ncol        = 1,
    rel_heights = c(0.09, 1)
  )
}

# ============================================================
# 3. 域 × 分组 → 返回 Phylum + Order 纵向堆叠块
# ============================================================
build_domain_block <- function(domain,
                               group_col,
                               group_order,
                               fill_colors,
                               rel_abund_thres,
                               freq_thres) {
  
  cat(paste0("  >> ", domain, " / ", group_col, "\n"))
  
  # 数据预处理
  fd <- clone(mt)
  fd$filter_taxa(rel_abund = rel_abund_thres, freq = freq_thres)
  fd$tax_table <- subset(fd$tax_table,
                         Domain == paste0("d__", domain))
  fd$cal_abund()
  
  # 逐层级作图，保存 CSV
  plots <- lapply(LEVELS, function(lv) {
    p <- create_taxa_plot(fd, lv, group_col, group_order, fill_colors)
    # CSV
    write.csv(
      fd$abund_list[[lv]],   # 或用 t_diff$res_abund（在函数外需重建）
      paste0(domain, "_", group_col, "_", lv, "_Top", TOP_N, ".csv"),
      row.names = FALSE
    )
    p
  })
  names(plots) <- LEVELS
  
  valid <- Filter(Negate(is.null), plots)
  
  if (length(valid) == 0) {
    return(ggdraw() +
             draw_label("No significant taxa", size = 9, color = "gray60"))
  }
  
  # Phylum + Order 纵向堆叠（等高）
  plot_grid(plotlist = valid, ncol = 1)
}

# ============================================================
# 4. 构建共享图例（水平方向）
# ============================================================
make_legend <- function(group_order, fill_colors, title_text) {
  df <- data.frame(Group = factor(group_order, levels = group_order),
                   v = 1)
  lp <- ggplot(df, aes(x = v, y = Group, fill = Group)) +
    geom_col() +
    scale_fill_manual(values = fill_colors, name = title_text) +
    theme_void() +
    theme(
      legend.position  = "top",
      legend.direction = "horizontal",
      legend.title     = element_text(size = FONT_SIZE,     face = "bold"),
      legend.text      = element_text(size = FONT_SIZE - 1),
      legend.key.size  = unit(0.4, "cm"),
      legend.spacing.x = unit(0.2, "cm")
    )
  get_legend(lp)
}

# ============================================================
# 5. 构建单列（图例 + Bacteria块 + Archaea块）
# ============================================================
build_column <- function(group_col,
                         group_order,
                         fill_colors,
                         bac_params,   # list(rel_abund_thres, freq_thres)
                         arc_params) {
  
  bac_block <- build_domain_block(
    domain          = "Bacteria",
    group_col       = group_col,
    group_order     = group_order,
    fill_colors     = fill_colors,
    rel_abund_thres = bac_params$rel_abund_thres,
    freq_thres      = bac_params$freq_thres
  )
  
  arc_block <- build_domain_block(
    domain          = "Archaea",
    group_col       = group_col,
    group_order     = group_order,
    fill_colors     = fill_colors,
    rel_abund_thres = arc_params$rel_abund_thres,
    freq_thres      = arc_params$freq_thres
  )
  
  # 域标签
  bac_label <- ggdraw() +
    draw_label("Bacteria", fontface = "bold", size = FONT_SIZE + 2,
               x = 0.01, hjust = 0, color = "#2C3E50")
  arc_label <- ggdraw() +
    draw_label("Archaea", fontface = "bold", size = FONT_SIZE + 2,
               x = 0.01, hjust = 0, color = "#2C3E50")
  
  bac_with_label <- plot_grid(bac_label, bac_block,
                              ncol        = 1,
                              rel_heights = c(0.04, 1))
  arc_with_label <- plot_grid(arc_label, arc_block,
                              ncol        = 1,
                              rel_heights = c(0.04, 1))
  
  # 图例
  legend <- make_legend(group_order, fill_colors, group_col)
  
  # 列拼合：图例 + Bacteria（2/3）+ Archaea（1/3）
  plot_grid(
    legend,
    bac_with_label,
    arc_with_label,
    ncol        = 1,
    rel_heights = c(0.06, 2, 1)
  )
}

# ============================================================
# 6. 主执行：构建双列并输出单张 A4 PDF
# ============================================================
cat(strrep("=", 60), "\n")
cat("开始构建 Figure 4 ...\n")
cat(strrep("=", 60), "\n\n")

# ---- 左列：Plant ----
cat("[ 左列 — Plant ]\n")
col_plant <- build_column(
  group_col   = "Plant",
  group_order = PLANT_ORDER,
  fill_colors = PLANT_COLORS,
  bac_params  = list(rel_abund_thres = 0.001,    freq_thres = 0.1),
  arc_params  = list(rel_abund_thres = 0.0000001, freq_thres = 0.01)
)

# ---- 右列：Risk1 ----
cat("\n[ 右列 — Risk1 ]\n")
col_risk <- build_column(
  group_col   = "Risk1",
  group_order = RISK_ORDER,
  fill_colors = RISK_COLORS,
  bac_params  = list(rel_abund_thres = 0.001,    freq_thres = 0.1),
  arc_params  = list(rel_abund_thres = 0.0000001, freq_thres = 0.01)
)

# ---- 整体标题 ----
main_title <- ggdraw() +
  draw_label(
    "Differentially Abundant Microbial Taxa (ANOVA, Top 15)",
    fontface = "bold", size = FONT_SIZE + 3,
    x = 0.5, hjust = 0.5
  )

# ---- 列标题行（Plant | Risk1）----
col_headers <- plot_grid(
  ggdraw() + draw_label("Plant Type", fontface = "bold",
                        size = FONT_SIZE + 1, x = 0.5, hjust = 0.5,
                        color = "#555555"),
  ggdraw() + draw_label("Risk Level", fontface = "bold",
                        size = FONT_SIZE + 1, x = 0.5, hjust = 0.5,
                        color = "#555555"),
  ncol = 2
)

# ---- 双列并排 ----
two_cols <- plot_grid(
  col_plant, col_risk,
  ncol        = 2,
  rel_widths  = c(1, 1)
)

# ---- 最终页面拼合 ----
figure4 <- plot_grid(
  main_title,
  col_headers,
  two_cols,
  ncol        = 1,
  rel_heights = c(0.03, 0.03, 1)
)

# ---- 保存 A4 纵向 PDF ----
ggsave(
  "Figure4_Plant_Risk_BacArc_A4_portrait.pdf",
  figure4,
  width  = 210,
  height = 297,
  units  = "mm",
  device = "pdf"
)

cat("\n", strrep("=", 60), "\n")
cat("✓ 完成！输出文件：\n")
cat("  Figure4_Plant_Risk_BacArc_A4_portrait.pdf\n")
cat("  CSV: <Domain>_<Group>_<Level>_Top15.csv × 8 个\n")
cat(strrep("=", 60), "\n")
###################################################################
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


#A5合并到一张图中 - 优化16S标签显示各自top5####
# 1. Load necessary libraries####
library(microeco)
library(ggplot2)
library(ggrepel)
library(gridExtra)
library(grid)

# 2. Prepare the dataset for analysis########
Archaea <- clone(mt)
Archaea$tax_table <- subset(Archaea$tax_table, Domain == "d__Archaea")
Archaea$tidy_dataset()
Archaea
Archaea$cal_abund()
class(Archaea$taxa_abund)
Archaea$save_abund(dirpath = "Archaea_abund")
mt_sub <- Archaea$clone()

# Define the three pairwise comparisons
comparisons <- list(
  c("Tree", "Shrub"),
  c("Tree", "Grass"),
  c("Shrub", "Grass")
)

# Initialize a list to store the ANCOM-BC2 results
t_results <- list()

# 3. Perform pairwise differential abundance analysis using a loop######
for (comp in comparisons) {
  mt_temp <- mt_sub$clone()
  mt_temp$sample_table <- mt_temp$sample_table[mt_temp$sample_table$Plant %in% comp, ]
  mt_temp$otu_table <- mt_temp$otu_table[, rownames(mt_temp$sample_table)]
  
  t_result <- trans_diff$new(
    dataset = mt_temp,
    method = "ancombc2",
    group = "Plant",
    taxa_level = "Genus",
    filter_thres = 0.0000001
  )
  
  t_results[[paste(comp[1], comp[2], sep = "_vs_")]] <- t_result
}

# 4. Enhanced custom function with optimized 16S labeling####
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
  
  # Optimized function for 16S taxa labeling
  extract_best_taxa_label <- function(taxa_string) {
    # Remove any leading/trailing whitespace
    taxa_string <- trimws(taxa_string)
    
    # Extract different taxonomic levels
    genus_match <- regmatches(taxa_string, regexpr("g__[^|;]+", taxa_string))
    family_match <- regmatches(taxa_string, regexpr("f__[^|;]+", taxa_string))
    order_match <- regmatches(taxa_string, regexpr("o__[^|;]+", taxa_string))
    
    # Priority: Genus > Family > Order
    if (length(genus_match) > 0) {
      genus <- sub("g__", "", genus_match)
      # Check if genus is not empty, "uncultured", "unclassified" or similar
      if (nchar(genus) > 0 && 
          !grepl("uncultured|unclassified|unidentified|unknown|Incertae", genus, ignore.case = TRUE)) {
        return(genus)
      }
    }
    
    # If genus is not informative, try family
    if (length(family_match) > 0) {
      family <- sub("f__", "", family_match)
      if (nchar(family) > 0 && 
          !grepl("uncultured|unclassified|unidentified|unknown|Incertae", family, ignore.case = TRUE)) {
        return(paste0(family, " (f)"))
      }
    }
    
    # If family is not informative, try order
    if (length(order_match) > 0) {
      order <- sub("o__", "", order_match)
      if (nchar(order) > 0 && 
          !grepl("uncultured|unclassified|unidentified|unknown|Incertae", order, ignore.case = TRUE)) {
        return(paste0(order, " (o)"))
      }
    }
    
    # If nothing works, return a shortened version of the original
    return(substr(taxa_string, 1, 20))
  }
  
  # Prepare labels for top taxa - ensure balanced representation
  res$label <- ""
  sig_res <- res[res$Significance != ns_label, ]
  if (nrow(sig_res) > 0) {
    if (show_all_sig) {
      res$label[res$Significance != ns_label] <- sapply(res$Taxa[res$Significance != ns_label], 
                                                        extract_best_taxa_label)
    } else {
      # Separate enriched taxa by direction
      up_sig <- sig_res[sig_res$Significance == up_label, ]
      down_sig <- sig_res[sig_res$Significance == down_label, ]
      
      # Get top N/2 from each direction based on |LFC|
      n_per_group <- ceiling(top_n / 2)
      
      top_up <- data.frame()
      top_down <- data.frame()
      
      if (nrow(up_sig) > 0) {
        up_sig <- up_sig[order(abs(up_sig$lfc), decreasing = TRUE), ]
        up_sig <- up_sig[!duplicated(up_sig$Taxa), ]
        top_up <- head(up_sig, min(n_per_group, nrow(up_sig)))
      }
      
      if (nrow(down_sig) > 0) {
        down_sig <- down_sig[order(abs(down_sig$lfc), decreasing = TRUE), ]
        down_sig <- down_sig[!duplicated(down_sig$Taxa), ]
        top_down <- head(down_sig, min(n_per_group, nrow(down_sig)))
      }
      
      # Combine top taxa from both directions
      top_taxa <- rbind(top_up, top_down)
      
      if (nrow(top_taxa) > 0) {
        res$label[match(top_taxa$Taxa, res$Taxa)] <- sapply(top_taxa$Taxa, extract_best_taxa_label)
      }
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

# 5. Generate all three volcano plots#####
plot_list <- list()
for (comp in names(t_results)) {
  comparison <- strsplit(comp, "_vs_")[[1]]
  base <- comparison[1]
  other <- comparison[2]
  plot_list[[comp]] <- plot_volcano_label(t_results[[comp]], base, other, 
                                          padj_thresh = 0.05, lfc_thresh = 0.3, 
                                          top_n = 10)
}

# 6. Combine plots into one row on A5 paper######
# A5 dimensions: 148mm x 210mm (5.83 x 8.27 inches) in landscape becomes 210mm x 148mm
combined_plot <- grid.arrange(
  grobs = plot_list,
  ncol = 3,
  nrow = 1
)

# 7. Save combined plot to A5 landscape#######
ggsave("Archaea_volcano_combined_A5_landscape.png", 
       plot = combined_plot, 
       width = 210, height = 148, units = "mm", 
       dpi = 600, bg = "white")

ggsave("Archaea_volcano_combined_A5_landscape.pdf", 
       plot = combined_plot, 
       width = 210, height = 148, units = "mm", 
       device = cairo_pdf)

print("Combined volcano plots saved as A5 landscape (210mm x 148mm)")
print("Labels optimized for 16S: Genus > Family (f) > Order (o)")

# Plant Bacteria A5合并到一张图中 - 优化16S标签显示各自top5####
# 1. Load necessary libraries####
library(microeco)
library(ggplot2)
library(ggrepel)
library(gridExtra)
library(grid)

# 2. Prepare the dataset for analysis########
Bacteria <- clone(mt)
Bacteria$tax_table <- subset(Bacteria$tax_table, Domain == "d__Bacteria")
Bacteria$tidy_dataset()
Bacteria
Bacteria$cal_abund()
class(Bacteria$taxa_abund)
Bacteria$save_abund(dirpath = "Bacteria_abund")
mt_sub <- Bacteria$clone()

# Define the three pairwise comparisons
comparisons <- list(
  c("Tree", "Shrub"),
  c("Tree", "Grass"),
  c("Shrub", "Grass")
)

# Initialize a list to store the ANCOM-BC2 results
t_results <- list()

# 3. Perform pairwise differential abundance analysis using a loop######
for (comp in comparisons) {
  mt_temp <- mt_sub$clone()
  mt_temp$sample_table <- mt_temp$sample_table[mt_temp$sample_table$Plant %in% comp, ]
  mt_temp$otu_table <- mt_temp$otu_table[, rownames(mt_temp$sample_table)]
  
  t_result <- trans_diff$new(
    dataset = mt_temp,
    method = "ancombc2",
    group = "Plant",
    taxa_level = "Genus",
    filter_thres = 0.0000001
  )
  
  t_results[[paste(comp[1], comp[2], sep = "_vs_")]] <- t_result
}

# 4. Enhanced custom function with optimized 16S labeling####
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
  
  # Optimized function for 16S taxa labeling
  extract_best_taxa_label <- function(taxa_string) {
    # Remove any leading/trailing whitespace
    taxa_string <- trimws(taxa_string)
    
    # Extract different taxonomic levels
    genus_match <- regmatches(taxa_string, regexpr("g__[^|;]+", taxa_string))
    family_match <- regmatches(taxa_string, regexpr("f__[^|;]+", taxa_string))
    order_match <- regmatches(taxa_string, regexpr("o__[^|;]+", taxa_string))
    
    # Priority: Genus > Family > Order
    if (length(genus_match) > 0) {
      genus <- sub("g__", "", genus_match)
      # Check if genus is not empty, "uncultured", "unclassified" or similar
      if (nchar(genus) > 0 && 
          !grepl("uncultured|unclassified|unidentified|unknown|Incertae", genus, ignore.case = TRUE)) {
        return(genus)
      }
    }
    
    # If genus is not informative, try family
    if (length(family_match) > 0) {
      family <- sub("f__", "", family_match)
      if (nchar(family) > 0 && 
          !grepl("uncultured|unclassified|unidentified|unknown|Incertae", family, ignore.case = TRUE)) {
        return(paste0(family, " (f)"))
      }
    }
    
    # If family is not informative, try order
    if (length(order_match) > 0) {
      order <- sub("o__", "", order_match)
      if (nchar(order) > 0 && 
          !grepl("uncultured|unclassified|unidentified|unknown|Incertae", order, ignore.case = TRUE)) {
        return(paste0(order, " (o)"))
      }
    }
    
    # If nothing works, return a shortened version of the original
    return(substr(taxa_string, 1, 20))
  }
  
  # Prepare labels for top taxa - ensure balanced representation
  res$label <- ""
  sig_res <- res[res$Significance != ns_label, ]
  if (nrow(sig_res) > 0) {
    if (show_all_sig) {
      res$label[res$Significance != ns_label] <- sapply(res$Taxa[res$Significance != ns_label], 
                                                        extract_best_taxa_label)
    } else {
      # Separate enriched taxa by direction
      up_sig <- sig_res[sig_res$Significance == up_label, ]
      down_sig <- sig_res[sig_res$Significance == down_label, ]
      
      # Get top N/2 from each direction based on |LFC|
      n_per_group <- ceiling(top_n / 2)
      
      top_up <- data.frame()
      top_down <- data.frame()
      
      if (nrow(up_sig) > 0) {
        up_sig <- up_sig[order(abs(up_sig$lfc), decreasing = TRUE), ]
        up_sig <- up_sig[!duplicated(up_sig$Taxa), ]
        top_up <- head(up_sig, min(n_per_group, nrow(up_sig)))
      }
      
      if (nrow(down_sig) > 0) {
        down_sig <- down_sig[order(abs(down_sig$lfc), decreasing = TRUE), ]
        down_sig <- down_sig[!duplicated(down_sig$Taxa), ]
        top_down <- head(down_sig, min(n_per_group, nrow(down_sig)))
      }
      
      # Combine top taxa from both directions
      top_taxa <- rbind(top_up, top_down)
      
      if (nrow(top_taxa) > 0) {
        res$label[match(top_taxa$Taxa, res$Taxa)] <- sapply(top_taxa$Taxa, extract_best_taxa_label)
      }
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

# 5. Generate all three volcano plots#####
plot_list <- list()
for (comp in names(t_results)) {
  comparison <- strsplit(comp, "_vs_")[[1]]
  base <- comparison[1]
  other <- comparison[2]
  plot_list[[comp]] <- plot_volcano_label(t_results[[comp]], base, other, 
                                          padj_thresh = 0.05, lfc_thresh = 0.3, 
                                          top_n = 10)
}

# 6. Combine plots into one row on A5 paper######
# A5 dimensions: 148mm x 210mm (5.83 x 8.27 inches) in landscape becomes 210mm x 148mm
combined_plot <- grid.arrange(
  grobs = plot_list,
  ncol = 3,
  nrow = 1
)

# 7. Save combined plot to A5 landscape#######
ggsave("Plant_Bacteria_volcano_combined_A5_landscape.png", 
       plot = combined_plot, 
       width = 210, height = 148, units = "mm", 
       dpi = 600, bg = "white")

ggsave("Plant_Bacteria_volcano_combined_A5_landscape.pdf", 
       plot = combined_plot, 
       width = 210, height = 148, units = "mm", 
       device = cairo_pdf)

print("Combined volcano plots saved as A5 landscape (210mm x 148mm)")
print("Labels optimized for 16S: Genus > Family (f) > Order (o)")
# Risk Bacteria A5合并到一张图中 - 优化16S标签显示各自top5####
# 1. Load necessary libraries####
library(microeco)
library(ggplot2)
library(ggrepel)
library(gridExtra)
library(grid)

# 2. Prepare the dataset for analysis########
Bacteria <- clone(mt)
Bacteria$tax_table <- subset(Bacteria$tax_table, Domain == "d__Bacteria")
Bacteria$tidy_dataset()
Bacteria
Bacteria$cal_abund()
class(Bacteria$taxa_abund)
Bacteria$save_abund(dirpath = "Bacteria_abund")
mt_sub <- Bacteria$clone()

# Define the three pairwise comparisons
comparisons <- list(
  c("1.Low.risk", "2.Moderate.risk"), 
  c("2.Moderate.risk", "3.High.risk"), 
  c("1.Low.risk", "3.High.risk")
)

# Initialize a list to store the ANCOM-BC2 results
t_results <- list()

# 3. Perform pairwise differential abundance analysis using a loop######
for (comp in comparisons) {
  mt_temp <- mt_sub$clone()
  mt_temp$sample_table <- mt_temp$sample_table[mt_temp$sample_table$Risk1 %in% comp, ]
  mt_temp$otu_table <- mt_temp$otu_table[, rownames(mt_temp$sample_table)]
  
  t_result <- trans_diff$new(
    dataset = mt_temp,
    method = "ancombc2",
    group = "Risk1",
    taxa_level = "Genus",
    filter_thres = 0.0000001
  )
  
  t_results[[paste(comp[1], comp[2], sep = "_vs_")]] <- t_result
}

# 4. Enhanced custom function with optimized 16S labeling####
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
  
  # Optimized function for 16S taxa labeling
  extract_best_taxa_label <- function(taxa_string) {
    # Remove any leading/trailing whitespace
    taxa_string <- trimws(taxa_string)
    
    # Extract different taxonomic levels
    genus_match <- regmatches(taxa_string, regexpr("g__[^|;]+", taxa_string))
    family_match <- regmatches(taxa_string, regexpr("f__[^|;]+", taxa_string))
    order_match <- regmatches(taxa_string, regexpr("o__[^|;]+", taxa_string))
    
    # Priority: Genus > Family > Order
    if (length(genus_match) > 0) {
      genus <- sub("g__", "", genus_match)
      # Check if genus is not empty, "uncultured", "unclassified" or similar
      if (nchar(genus) > 0 && 
          !grepl("uncultured|unclassified|unidentified|unknown|Incertae", genus, ignore.case = TRUE)) {
        return(genus)
      }
    }
    
    # If genus is not informative, try family
    if (length(family_match) > 0) {
      family <- sub("f__", "", family_match)
      if (nchar(family) > 0 && 
          !grepl("uncultured|unclassified|unidentified|unknown|Incertae", family, ignore.case = TRUE)) {
        return(paste0(family, " (f)"))
      }
    }
    
    # If family is not informative, try order
    if (length(order_match) > 0) {
      order <- sub("o__", "", order_match)
      if (nchar(order) > 0 && 
          !grepl("uncultured|unclassified|unidentified|unknown|Incertae", order, ignore.case = TRUE)) {
        return(paste0(order, " (o)"))
      }
    }
    
    # If nothing works, return a shortened version of the original
    return(substr(taxa_string, 1, 20))
  }
  
  # Prepare labels for top taxa - ensure balanced representation
  res$label <- ""
  sig_res <- res[res$Significance != ns_label, ]
  if (nrow(sig_res) > 0) {
    if (show_all_sig) {
      res$label[res$Significance != ns_label] <- sapply(res$Taxa[res$Significance != ns_label], 
                                                        extract_best_taxa_label)
    } else {
      # Separate enriched taxa by direction
      up_sig <- sig_res[sig_res$Significance == up_label, ]
      down_sig <- sig_res[sig_res$Significance == down_label, ]
      
      # Get top N/2 from each direction based on |LFC|
      n_per_group <- ceiling(top_n / 2)
      
      top_up <- data.frame()
      top_down <- data.frame()
      
      if (nrow(up_sig) > 0) {
        up_sig <- up_sig[order(abs(up_sig$lfc), decreasing = TRUE), ]
        up_sig <- up_sig[!duplicated(up_sig$Taxa), ]
        top_up <- head(up_sig, min(n_per_group, nrow(up_sig)))
      }
      
      if (nrow(down_sig) > 0) {
        down_sig <- down_sig[order(abs(down_sig$lfc), decreasing = TRUE), ]
        down_sig <- down_sig[!duplicated(down_sig$Taxa), ]
        top_down <- head(down_sig, min(n_per_group, nrow(down_sig)))
      }
      
      # Combine top taxa from both directions
      top_taxa <- rbind(top_up, top_down)
      
      if (nrow(top_taxa) > 0) {
        res$label[match(top_taxa$Taxa, res$Taxa)] <- sapply(top_taxa$Taxa, extract_best_taxa_label)
      }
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

# 5. Generate all three volcano plots#####
plot_list <- list()
for (comp in names(t_results)) {
  comparison <- strsplit(comp, "_vs_")[[1]]
  base <- comparison[1]
  other <- comparison[2]
  plot_list[[comp]] <- plot_volcano_label(t_results[[comp]], base, other, 
                                          padj_thresh = 0.05, lfc_thresh = 0.3, 
                                          top_n = 10)
}

# 6. Combine plots into one row on A5 paper######
# A5 dimensions: 148mm x 210mm (5.83 x 8.27 inches) in landscape becomes 210mm x 148mm
combined_plot <- grid.arrange(
  grobs = plot_list,
  ncol = 3,
  nrow = 1
)

# 7. Save combined plot to A5 landscape#######
ggsave("Risk_Bacteria_volcano_combined_A5_landscape.png", 
       plot = combined_plot, 
       width = 210, height = 148, units = "mm", 
       dpi = 600, bg = "white")

ggsave("Risk_Bacteria_volcano_combined_A5_landscape.pdf", 
       plot = combined_plot, 
       width = 210, height = 148, units = "mm", 
       device = cairo_pdf)

print("Combined volcano plots saved as A5 landscape (210mm x 148mm)")
print("Labels optimized for 16S: Genus > Family (f) > Order (o)")
# Plant Archaea A5合并到一张图中 - 使用完整分类标签####
# 1. Load necessary libraries####
library(microeco)
library(ggplot2)
library(ggrepel)
library(gridExtra)
library(grid)

# 2. Prepare the dataset for analysis########
Archaea <- clone(mt)
Archaea$tax_table <- subset(Archaea$tax_table, Domain == "d__Archaea")
Archaea$tidy_dataset()
Archaea
Archaea$cal_abund()
class(Archaea$taxa_abund)
Archaea$save_abund(dirpath = "Archaea_abund")
mt_sub <- Archaea$clone()

# Define the three pairwise comparisons
comparisons <- list(
  c("Tree", "Shrub"),
  c("Tree", "Grass"),
  c("Shrub", "Grass")
)

# Initialize a list to store the ANCOM-BC2 results
t_results <- list()

# 3. Perform pairwise differential abundance analysis using a loop######
for (comp in comparisons) {
  mt_temp <- mt_sub$clone()
  mt_temp$sample_table <- mt_temp$sample_table[mt_temp$sample_table$Plant %in% comp, ]
  mt_temp$otu_table <- mt_temp$otu_table[, rownames(mt_temp$sample_table)]
  
  t_result <- trans_diff$new(
    dataset = mt_temp,
    method = "ancombc2",
    group = "Plant",
    taxa_level = "Genus",
    filter_thres = 0.0000001
  )
  
  t_results[[paste(comp[1], comp[2], sep = "_vs_")]] <- t_result
}

# 4. Custom function with full taxonomic labels (like Document 2)####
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
  
  # Prepare labels for top taxa - FULL TAXONOMIC PATH (no simplification)
  res$label <- ""
  sig_res <- res[res$Significance != ns_label, ]
  if (nrow(sig_res) > 0) {
    if (show_all_sig) {
      # Show all significant taxa with full taxonomic labels
      res$label[res$Significance != ns_label] <- res$Taxa[res$Significance != ns_label]
    } else {
      # Separate enriched taxa by direction
      up_sig <- sig_res[sig_res$Significance == up_label, ]
      down_sig <- sig_res[sig_res$Significance == down_label, ]
      
      # Get top N/2 from each direction based on |LFC|
      n_per_group <- ceiling(top_n / 2)
      
      top_up <- data.frame()
      top_down <- data.frame()
      
      if (nrow(up_sig) > 0) {
        up_sig <- up_sig[order(abs(up_sig$lfc), decreasing = TRUE), ]
        up_sig <- up_sig[!duplicated(up_sig$Taxa), ]
        top_up <- head(up_sig, min(n_per_group, nrow(up_sig)))
      }
      
      if (nrow(down_sig) > 0) {
        down_sig <- down_sig[order(abs(down_sig$lfc), decreasing = TRUE), ]
        down_sig <- down_sig[!duplicated(down_sig$Taxa), ]
        top_down <- head(down_sig, min(n_per_group, nrow(down_sig)))
      }
      
      # Combine top taxa from both directions
      top_taxa <- rbind(top_up, top_down)
      
      if (nrow(top_taxa) > 0) {
        # Use FULL taxonomic path for labels (no simplification)
        res$label[match(top_taxa$Taxa, res$Taxa)] <- top_taxa$Taxa
      }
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

# 5. Generate all three volcano plots#####
plot_list <- list()
for (comp in names(t_results)) {
  comparison <- strsplit(comp, "_vs_")[[1]]
  base <- comparison[1]
  other <- comparison[2]
  plot_list[[comp]] <- plot_volcano_label(t_results[[comp]], base, other, 
                                          padj_thresh = 0.05, lfc_thresh = 0.3, 
                                          top_n = 10)
}

# 6. Combine plots into one row on A5 paper######
# A5 dimensions: 148mm x 210mm (5.83 x 8.27 inches) in landscape becomes 210mm x 148mm
combined_plot <- grid.arrange(
  grobs = plot_list,
  ncol = 3,
  nrow = 1
)

# 7. Save combined plot to A5 landscape#######
ggsave("Plant_Archaea_volcano_combined_A5_landscape.png", 
       plot = combined_plot, 
       width = 210, height = 148, units = "mm", 
       dpi = 600, bg = "white")

ggsave("Plant_Archaea_volcano_combined_A5_landscape.pdf", 
       plot = combined_plot, 
       width = 210, height = 148, units = "mm", 
       device = cairo_pdf)

print("Combined volcano plots saved as A5 landscape (210mm x 148mm)")
print("Labels now show FULL taxonomic classification (no simplification)")
# Risk Archaea A5合并到一张图中 - 使用完整分类标签####
# 1. Load necessary libraries####
library(microeco)
library(ggplot2)
library(ggrepel)
library(gridExtra)
library(grid)

# 2. Prepare the dataset for analysis########
Archaea <- clone(mt)
Archaea$tax_table <- subset(Archaea$tax_table, Domain == "d__Archaea")
Archaea$tidy_dataset()
Archaea
Archaea$cal_abund()
class(Archaea$taxa_abund)
Archaea$save_abund(dirpath = "Archaea_abund")
mt_sub <- Archaea$clone()

# Define the three pairwise comparisons
comparisons <- list(
  c("1.Low.risk", "2.Moderate.risk"), 
  c("2.Moderate.risk", "3.High.risk"), 
  c("1.Low.risk", "3.High.risk")
)

# Initialize a list to store the ANCOM-BC2 results
t_results <- list()

# 3. Perform pairwise differential abundance analysis using a loop######
for (comp in comparisons) {
  mt_temp <- mt_sub$clone()
  mt_temp$sample_table <- mt_temp$sample_table[mt_temp$sample_table$Risk1 %in% comp, ]
  mt_temp$otu_table <- mt_temp$otu_table[, rownames(mt_temp$sample_table)]
  
  t_result <- trans_diff$new(
    dataset = mt_temp,
    method = "ancombc2",
    group = "Risk1",
    taxa_level = "Genus",
    filter_thres = 0.0000001
  )
  
  t_results[[paste(comp[1], comp[2], sep = "_vs_")]] <- t_result
}

# 4. Custom function with full taxonomic labels (like Document 2)####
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
  
  # Prepare labels for top taxa - FULL TAXONOMIC PATH (no simplification)
  res$label <- ""
  sig_res <- res[res$Significance != ns_label, ]
  if (nrow(sig_res) > 0) {
    if (show_all_sig) {
      # Show all significant taxa with full taxonomic labels
      res$label[res$Significance != ns_label] <- res$Taxa[res$Significance != ns_label]
    } else {
      # Separate enriched taxa by direction
      up_sig <- sig_res[sig_res$Significance == up_label, ]
      down_sig <- sig_res[sig_res$Significance == down_label, ]
      
      # Get top N/2 from each direction based on |LFC|
      n_per_group <- ceiling(top_n / 2)
      
      top_up <- data.frame()
      top_down <- data.frame()
      
      if (nrow(up_sig) > 0) {
        up_sig <- up_sig[order(abs(up_sig$lfc), decreasing = TRUE), ]
        up_sig <- up_sig[!duplicated(up_sig$Taxa), ]
        top_up <- head(up_sig, min(n_per_group, nrow(up_sig)))
      }
      
      if (nrow(down_sig) > 0) {
        down_sig <- down_sig[order(abs(down_sig$lfc), decreasing = TRUE), ]
        down_sig <- down_sig[!duplicated(down_sig$Taxa), ]
        top_down <- head(down_sig, min(n_per_group, nrow(down_sig)))
      }
      
      # Combine top taxa from both directions
      top_taxa <- rbind(top_up, top_down)
      
      if (nrow(top_taxa) > 0) {
        # Use FULL taxonomic path for labels (no simplification)
        res$label[match(top_taxa$Taxa, res$Taxa)] <- top_taxa$Taxa
      }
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

# 5. Generate all three volcano plots#####
plot_list <- list()
for (comp in names(t_results)) {
  comparison <- strsplit(comp, "_vs_")[[1]]
  base <- comparison[1]
  other <- comparison[2]
  plot_list[[comp]] <- plot_volcano_label(t_results[[comp]], base, other, 
                                          padj_thresh = 0.05, lfc_thresh = 0.3, 
                                          top_n = 10)
}

# 6. Combine plots into one row on A5 paper######
# A5 dimensions: 148mm x 210mm (5.83 x 8.27 inches) in landscape becomes 210mm x 148mm
combined_plot <- grid.arrange(
  grobs = plot_list,
  ncol = 3,
  nrow = 1
)

# 7. Save combined plot to A5 landscape#######
ggsave("Risk_Archaea_volcano_combined_A5_landscape.png", 
       plot = combined_plot, 
       width = 210, height = 148, units = "mm", 
       dpi = 600, bg = "white")

ggsave("Risk_Archaea_volcano_combined_A5_landscape.pdf", 
       plot = combined_plot, 
       width = 210, height = 148, units = "mm", 
       device = cairo_pdf)

print("Combined volcano plots saved as A5 landscape (210mm x 148mm)")
print("Labels now show FULL taxonomic classification (no simplification)")


#合并Plant和Risk 到一张A4竖版中####
# 完整代码：生成4张A5火山图并合并为A4竖版 (4行1列)
# A. Plant - Bacteria
# B. Risk - Bacteria
# C. Plant - Archaea
# D. Risk - Archaea
# =================================================
# 1. Load necessary libraries ####
library(microeco)
library(ggplot2)
library(ggrepel)
library(gridExtra)
library(grid)

# 2. Define the enhanced plotting function ####
plot_volcano_label <- function(trans_diff_obj, base, other, 
                               padj_thresh = 0.05, lfc_thresh = 0.3,
                               top_n = 10, show_all_sig = FALSE,
                               point_size = 1.8, alpha = 0.7, font_size = 2.5,
                               use_optimized_labels = TRUE) {
  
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
  # sign fix 20261230: reference level is the alphabetically first group name.
  # Plant titles put the alphabetically later name on the left (base > other): lfc > 0 = base, unchanged.
  # CSAI titles put the alphabetically earlier name on the left (base < other): lfc > 0 = other.
  pos_label <- if (base < other) down_label else up_label
  neg_label <- if (base < other) up_label else down_label
  res$Significance[res$P.adj < padj_thresh & res$lfc > lfc_thresh] <- pos_label
  res$Significance[res$P.adj < padj_thresh & res$lfc < -lfc_thresh] <- neg_label
  
  up_count <- sum(res$Significance == up_label, na.rm = TRUE)
  down_count <- sum(res$Significance == down_label, na.rm = TRUE)
  
  # Optimized function for 16S taxa labeling (for Bacteria)
  extract_best_taxa_label <- function(taxa_string) {
    taxa_string <- trimws(taxa_string)
    genus_match <- regmatches(taxa_string, regexpr("g__[^|;]+", taxa_string))
    family_match <- regmatches(taxa_string, regexpr("f__[^|;]+", taxa_string))
    order_match <- regmatches(taxa_string, regexpr("o__[^|;]+", taxa_string))
    
    if (length(genus_match) > 0) {
      genus <- sub("g__", "", genus_match)
      if (nchar(genus) > 0 && 
          !grepl("uncultured|unclassified|unidentified|unknown|Incertae", genus, ignore.case = TRUE)) {
        return(genus)
      }
    }
    
    if (length(family_match) > 0) {
      family <- sub("f__", "", family_match)
      if (nchar(family) > 0 && 
          !grepl("uncultured|unclassified|unidentified|unknown|Incertae", family, ignore.case = TRUE)) {
        return(paste0(family, " (f)"))
      }
    }
    
    if (length(order_match) > 0) {
      order <- sub("o__", "", order_match)
      if (nchar(order) > 0 && 
          !grepl("uncultured|unclassified|unidentified|unknown|Incertae", order, ignore.case = TRUE)) {
        return(paste0(order, " (o)"))
      }
    }
    
    return(substr(taxa_string, 1, 20))
  }
  
  # Prepare labels for top taxa
  res$label <- ""
  sig_res <- res[res$Significance != ns_label, ]
  if (nrow(sig_res) > 0) {
    if (show_all_sig) {
      if (use_optimized_labels) {
        res$label[res$Significance != ns_label] <- sapply(res$Taxa[res$Significance != ns_label], 
                                                          extract_best_taxa_label)
      } else {
        res$label[res$Significance != ns_label] <- res$Taxa[res$Significance != ns_label]
      }
    } else {
      up_sig <- sig_res[sig_res$Significance == up_label, ]
      down_sig <- sig_res[sig_res$Significance == down_label, ]
      n_per_group <- ceiling(top_n / 2)
      
      top_up <- data.frame()
      top_down <- data.frame()
      
      if (nrow(up_sig) > 0) {
        up_sig <- up_sig[order(abs(up_sig$lfc), decreasing = TRUE), ]
        up_sig <- up_sig[!duplicated(up_sig$Taxa), ]
        top_up <- head(up_sig, min(n_per_group, nrow(up_sig)))
      }
      
      if (nrow(down_sig) > 0) {
        down_sig <- down_sig[order(abs(down_sig$lfc), decreasing = TRUE), ]
        down_sig <- down_sig[!duplicated(down_sig$Taxa), ]
        top_down <- head(down_sig, min(n_per_group, nrow(down_sig)))
      }
      
      top_taxa <- rbind(top_up, top_down)
      
      if (nrow(top_taxa) > 0) {
        if (use_optimized_labels) {
          res$label[match(top_taxa$Taxa, res$Taxa)] <- sapply(top_taxa$Taxa, extract_best_taxa_label)
        } else {
          res$label[match(top_taxa$Taxa, res$Taxa)] <- top_taxa$Taxa
        }
      }
    }
  }
  
  # Modern color scheme
  shape_values <- c(24, 21, 25)
  fill_values <- c("#E64B35", "#CCCCCC", "#4DBBD5")
  color_values <- c("#B03A2E", "#666666", "#2874A6")
  names(shape_values) <- names(fill_values) <- names(color_values) <- 
    c(up_label, ns_label, down_label)
  
  # Create enhanced ggplot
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

# 3. Function to generate volcano plots for comparisons ####
generate_volcano_plots <- function(dataset, comparisons, group_var, 
                                   use_optimized_labels = TRUE) {
  plot_list <- list()
  
  for (comp in comparisons) {
    mt_temp <- dataset$clone()
    mt_temp$sample_table <- mt_temp$sample_table[mt_temp$sample_table[[group_var]] %in% comp, ]
    mt_temp$otu_table <- mt_temp$otu_table[, rownames(mt_temp$sample_table)]
    
    t_result <- trans_diff$new(
      dataset = mt_temp,
      method = "ancombc2",
      group = group_var,
      taxa_level = "Genus",
      filter_thres = 0.0000001
    )
    
    base <- comp[1]
    other <- comp[2]
    plot_list[[paste(comp[1], comp[2], sep = "_vs_")]] <- 
      plot_volcano_label(t_result, base, other, 
                         padj_thresh = 0.05, lfc_thresh = 0.3, 
                         top_n = 10, use_optimized_labels = use_optimized_labels)
  }
  
  return(plot_list)
}

# ====================
# SECTION A: Plant - Bacteria
# ====================
cat("\n=== Generating A: Plant - Bacteria ===\n")
Bacteria_Plant <- clone(mt)
Bacteria_Plant$tax_table <- subset(Bacteria_Plant$tax_table, Domain == "d__Bacteria")
Bacteria_Plant$tidy_dataset()
Bacteria_Plant$cal_abund()

comparisons_plant <- list(
  c("Tree", "Shrub"),
  c("Tree", "Grass"),
  c("Shrub", "Grass")
)

plots_A <- generate_volcano_plots(Bacteria_Plant, comparisons_plant, "Plant", 
                                  use_optimized_labels = TRUE)

plot_A <- grid.arrange(grobs = plots_A, ncol = 3, nrow = 1)

# ====================
# SECTION B: Risk - Bacteria
# ====================
cat("\n=== Generating B: Risk - Bacteria ===\n")
Bacteria_Risk <- clone(mt)
Bacteria_Risk$tax_table <- subset(Bacteria_Risk$tax_table, Domain == "d__Bacteria")
Bacteria_Risk$tidy_dataset()
Bacteria_Risk$cal_abund()

comparisons_risk <- list(
  c("1.Low.risk", "2.Moderate.risk"), 
  c("2.Moderate.risk", "3.High.risk"), 
  c("1.Low.risk", "3.High.risk")
)

plots_B <- generate_volcano_plots(Bacteria_Risk, comparisons_risk, "Risk1", 
                                  use_optimized_labels = TRUE)

plot_B <- grid.arrange(grobs = plots_B, ncol = 3, nrow = 1)

# ====================
# SECTION C: Plant - Archaea
# ====================
cat("\n=== Generating C: Plant - Archaea ===\n")
Archaea_Plant <- clone(mt)
Archaea_Plant$tax_table <- subset(Archaea_Plant$tax_table, Domain == "d__Archaea")
Archaea_Plant$tidy_dataset()
Archaea_Plant$cal_abund()

plots_C <- generate_volcano_plots(Archaea_Plant, comparisons_plant, "Plant", 
                                  use_optimized_labels = FALSE)

plot_C <- grid.arrange(grobs = plots_C, ncol = 3, nrow = 1)

# ====================
# SECTION D: Risk - Archaea
# ====================
cat("\n=== Generating D: Risk - Archaea ===\n")
Archaea_Risk <- clone(mt)
Archaea_Risk$tax_table <- subset(Archaea_Risk$tax_table, Domain == "d__Archaea")
Archaea_Risk$tidy_dataset()
Archaea_Risk$cal_abund()

plots_D <- generate_volcano_plots(Archaea_Risk, comparisons_risk, "Risk1", 
                                  use_optimized_labels = FALSE)

plot_D <- grid.arrange(grobs = plots_D, ncol = 3, nrow = 1)

# ====================
# COMBINE ALL 4 PANELS INTO A4 PORTRAIT
# ====================
cat("\n=== Combining all 4 panels into A4 portrait ===\n")

# Create combined grobs for each section (3 plots in a row)
grob_A <- arrangeGrob(grobs = plots_A, ncol = 3, nrow = 1)
grob_B <- arrangeGrob(grobs = plots_B, ncol = 3, nrow = 1)
grob_C <- arrangeGrob(grobs = plots_C, ncol = 3, nrow = 1)
grob_D <- arrangeGrob(grobs = plots_D, ncol = 3, nrow = 1)

# Create panel labels as separate text grobs
label_A <- textGrob("A. Plant - Bacteria", x = 0.02, y = 0.98, 
                    just = c("left", "top"),
                    gp = gpar(fontsize = 14, fontface = "bold", col = "black"))
label_B <- textGrob("B. Risk - Bacteria", x = 0.02, y = 0.98, 
                    just = c("left", "top"),
                    gp = gpar(fontsize = 14, fontface = "bold", col = "black"))
label_C <- textGrob("C. Plant - Archaea", x = 0.02, y = 0.98, 
                    just = c("left", "top"),
                    gp = gpar(fontsize = 14, fontface = "bold", col = "black"))
label_D <- textGrob("D. Risk - Archaea", x = 0.02, y = 0.98, 
                    just = c("left", "top"),
                    gp = gpar(fontsize = 14, fontface = "bold", col = "black"))

# Combine labels with plots using gTree
panel_A <- gTree(children = gList(grob_A, label_A))
panel_B <- gTree(children = gList(grob_B, label_B))
panel_C <- gTree(children = gList(grob_C, label_C))
panel_D <- gTree(children = gList(grob_D, label_D))

# Combine into 4 rows × 1 column on A4 portrait (210mm × 297mm)
final_plot <- arrangeGrob(
  panel_A,
  panel_B,
  panel_C,
  panel_D,
  ncol = 1,
  nrow = 4,
  heights = c(1, 1, 1, 1)
)

# Save final combined plot
ggsave("Combined_4panels_A4_portrait.png", 
       plot = final_plot, 
       width = 210, 
       height = 297, 
       units = "mm", 
       dpi = 600, 
       bg = "white")

ggsave("Combined_4panels_A4_portrait.pdf", 
       plot = final_plot, 
       width = 210, 
       height = 297, 
       units = "mm", 
       device = cairo_pdf)

# Or use grid.draw to display and save
png("Combined_4panels_A4_portrait.png", 
    width = 210, height = 297, units = "mm", res = 600)
grid.draw(final_plot)
dev.off()

pdf("Combined_4panels_A4_portrait.pdf", 
    width = 210/25.4, height = 297/25.4)
grid.draw(final_plot)
dev.off()

cat("\n========================================\n")
cat("✓ ALL DONE!\n")
cat("========================================\n")
cat("Generated plots:\n")
cat("  A. Plant - Bacteria (optimized 16S labels)\n")
cat("  B. Risk - Bacteria (optimized 16S labels)\n")
cat("  C. Plant - Archaea (full taxonomic labels)\n")
cat("  D. Risk - Archaea (full taxonomic labels)\n")
cat("\nLayout: 4 rows × 1 column on A4 portrait (210mm × 297mm)\n")
cat("\nFiles saved:\n")
cat("  - Combined_4panels_A4_portrait.png (600 DPI)\n")
cat("  - Combined_4panels_A4_portrait.pdf\n")
cat("========================================\n")

#统一配色####
#Plant中Grass 绿色 Shrub 橘色 Tree 紫色；Risk 中 Low 绿色 Moderate 橘色 High 紫色
# 完整代码：生成4张A5火山图并合并为A4竖版 (4行1列)
# 统一使用上三角形状 (24，21，24)，统一配色方案
# A. Plant - Bacteria
# B. Risk - Bacteria
# C. Plant - Archaea
# D. Risk - Archaea
# =================================================
# 1. Load necessary libraries ####
library(microeco)
library(ggplot2)
library(ggrepel)
library(gridExtra)
library(grid)

# 2. Define the enhanced plotting function ####
plot_volcano_label <- function(trans_diff_obj, base, other, 
                               padj_thresh = 0.05, lfc_thresh = 0.3,
                               top_n = 10, show_all_sig = FALSE,
                               point_size = 1.8, alpha = 0.7, font_size = 2.5,
                               use_optimized_labels = TRUE,
                               base_color = NULL, other_color = NULL) {
  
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
  # sign fix 20261230: reference level is the alphabetically first group name.
  # Plant titles put the alphabetically later name on the left (base > other): lfc > 0 = base, unchanged.
  # CSAI titles put the alphabetically earlier name on the left (base < other): lfc > 0 = other.
  pos_label <- if (base < other) down_label else up_label
  neg_label <- if (base < other) up_label else down_label
  res$Significance[res$P.adj < padj_thresh & res$lfc > lfc_thresh] <- pos_label
  res$Significance[res$P.adj < padj_thresh & res$lfc < -lfc_thresh] <- neg_label
  
  up_count <- sum(res$Significance == up_label, na.rm = TRUE)
  down_count <- sum(res$Significance == down_label, na.rm = TRUE)
  
  # Optimized function for 16S taxa labeling (for Bacteria)
  extract_best_taxa_label <- function(taxa_string) {
    taxa_string <- trimws(taxa_string)
    genus_match <- regmatches(taxa_string, regexpr("g__[^|;]+", taxa_string))
    family_match <- regmatches(taxa_string, regexpr("f__[^|;]+", taxa_string))
    order_match <- regmatches(taxa_string, regexpr("o__[^|;]+", taxa_string))
    
    if (length(genus_match) > 0) {
      genus <- sub("g__", "", genus_match)
      if (nchar(genus) > 0 && 
          !grepl("uncultured|unclassified|unidentified|unknown|Incertae", genus, ignore.case = TRUE)) {
        return(genus)
      }
    }
    
    if (length(family_match) > 0) {
      family <- sub("f__", "", family_match)
      if (nchar(family) > 0 && 
          !grepl("uncultured|unclassified|unidentified|unknown|Incertae", family, ignore.case = TRUE)) {
        return(paste0(family, " (f)"))
      }
    }
    
    if (length(order_match) > 0) {
      order <- sub("o__", "", order_match)
      if (nchar(order) > 0 && 
          !grepl("uncultured|unclassified|unidentified|unknown|Incertae", order, ignore.case = TRUE)) {
        return(paste0(order, " (o)"))
      }
    }
    
    return(substr(taxa_string, 1, 20))
  }
  
  # Prepare labels for top taxa
  res$label <- ""
  sig_res <- res[res$Significance != ns_label, ]
  if (nrow(sig_res) > 0) {
    if (show_all_sig) {
      if (use_optimized_labels) {
        res$label[res$Significance != ns_label] <- sapply(res$Taxa[res$Significance != ns_label], 
                                                          extract_best_taxa_label)
      } else {
        res$label[res$Significance != ns_label] <- res$Taxa[res$Significance != ns_label]
      }
    } else {
      up_sig <- sig_res[sig_res$Significance == up_label, ]
      down_sig <- sig_res[sig_res$Significance == down_label, ]
      n_per_group <- ceiling(top_n / 2)
      
      top_up <- data.frame()
      top_down <- data.frame()
      
      if (nrow(up_sig) > 0) {
        up_sig <- up_sig[order(abs(up_sig$lfc), decreasing = TRUE), ]
        up_sig <- up_sig[!duplicated(up_sig$Taxa), ]
        top_up <- head(up_sig, min(n_per_group, nrow(up_sig)))
      }
      
      if (nrow(down_sig) > 0) {
        down_sig <- down_sig[order(abs(down_sig$lfc), decreasing = TRUE), ]
        down_sig <- down_sig[!duplicated(down_sig$Taxa), ]
        top_down <- head(down_sig, min(n_per_group, nrow(down_sig)))
      }
      
      top_taxa <- rbind(top_up, top_down)
      
      if (nrow(top_taxa) > 0) {
        if (use_optimized_labels) {
          res$label[match(top_taxa$Taxa, res$Taxa)] <- sapply(top_taxa$Taxa, extract_best_taxa_label)
        } else {
          res$label[match(top_taxa$Taxa, res$Taxa)] <- top_taxa$Taxa
        }
      }
    }
  }
  
  # 使用上三角形状 (24，21，24)
  # 配色方案：base_color 和 other_color 由调用时指定
  shape_values <- c(24, 21, 24)  # 全部使用上三角
  fill_values <- c(base_color, "#CCCCCC", other_color)
  color_values <- c(base_color, "#666666", other_color)
  names(shape_values) <- names(fill_values) <- names(color_values) <- 
    c(up_label, ns_label, down_label)
  
  # Create enhanced ggplot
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

# 3. Function to generate volcano plots for comparisons ####
# 添加颜色映射参数
generate_volcano_plots <- function(dataset, comparisons, group_var, 
                                   use_optimized_labels = TRUE,
                                   color_map = NULL) {
  plot_list <- list()
  
  for (comp in comparisons) {
    mt_temp <- dataset$clone()
    mt_temp$sample_table <- mt_temp$sample_table[mt_temp$sample_table[[group_var]] %in% comp, ]
    mt_temp$otu_table <- mt_temp$otu_table[, rownames(mt_temp$sample_table)]
    
    t_result <- trans_diff$new(
      dataset = mt_temp,
      method = "ancombc2",
      group = group_var,
      taxa_level = "Genus",
      filter_thres = 0.0000001
    )
    
    base <- comp[1]
    other <- comp[2]
    
    # 从颜色映射中获取对应颜色
    base_color <- if (!is.null(color_map)) color_map[[base]] else "#E64B35"
    other_color <- if (!is.null(color_map)) color_map[[other]] else "#4DBBD5"
    
    plot_list[[paste(comp[1], comp[2], sep = "_vs_")]] <- 
      plot_volcano_label(t_result, base, other, 
                         padj_thresh = 0.05, lfc_thresh = 0.3, 
                         top_n = 10, use_optimized_labels = use_optimized_labels,
                         base_color = base_color, other_color = other_color)
  }
  
  return(plot_list)
}

# 4. 定义颜色映射 ####
# Plant: Grass 绿色, Shrub 橘色, Tree 紫色
plant_colors <- list(
  "Tree" = "#9370DB",      # 紫色
  "Shrub" = "#FF8C00",     # 橘色
  "Grass" = "#32CD32"      # 绿色
)

# Risk: Low 绿色, Moderate 橘色, High 紫色
risk_colors <- list(
  "1.Low.risk" = "#32CD32",       # 绿色
  "2.Moderate.risk" = "#FF8C00",  # 橘色
  "3.High.risk" = "#9370DB"       # 紫色
)

# ====================
# SECTION A: Plant - Bacteria
# ====================
cat("\n=== Generating A: Plant - Bacteria ===\n")
Bacteria_Plant <- clone(mt)
Bacteria_Plant$tax_table <- subset(Bacteria_Plant$tax_table, Domain == "d__Bacteria")
Bacteria_Plant$tidy_dataset()
Bacteria_Plant$cal_abund()

comparisons_plant <- list(
  c("Tree", "Shrub"),
  c("Tree", "Grass"),
  c("Shrub", "Grass")
)

plots_A <- generate_volcano_plots(Bacteria_Plant, comparisons_plant, "Plant", 
                                  use_optimized_labels = TRUE,
                                  color_map = plant_colors)

plot_A <- grid.arrange(grobs = plots_A, ncol = 3, nrow = 1)

# ====================
# SECTION B: Risk - Bacteria
# ====================
cat("\n=== Generating B: Risk - Bacteria ===\n")
Bacteria_Risk <- clone(mt)
Bacteria_Risk$tax_table <- subset(Bacteria_Risk$tax_table, Domain == "d__Bacteria")
Bacteria_Risk$tidy_dataset()
Bacteria_Risk$cal_abund()

comparisons_risk <- list(
  c("1.Low.risk", "2.Moderate.risk"), 
  c("2.Moderate.risk", "3.High.risk"), 
  c("1.Low.risk", "3.High.risk")
)

plots_B <- generate_volcano_plots(Bacteria_Risk, comparisons_risk, "Risk1", 
                                  use_optimized_labels = TRUE,
                                  color_map = risk_colors)

plot_B <- grid.arrange(grobs = plots_B, ncol = 3, nrow = 1)

# ====================
# SECTION C: Plant - Archaea
# ====================
cat("\n=== Generating C: Plant - Archaea ===\n")
Archaea_Plant <- clone(mt)
Archaea_Plant$tax_table <- subset(Archaea_Plant$tax_table, Domain == "d__Archaea")
Archaea_Plant$tidy_dataset()
Archaea_Plant$cal_abund()

plots_C <- generate_volcano_plots(Archaea_Plant, comparisons_plant, "Plant", 
                                  use_optimized_labels = FALSE,
                                  color_map = plant_colors)

plot_C <- grid.arrange(grobs = plots_C, ncol = 3, nrow = 1)

# ====================
# SECTION D: Risk - Archaea
# ====================
cat("\n=== Generating D: Risk - Archaea ===\n")
Archaea_Risk <- clone(mt)
Archaea_Risk$tax_table <- subset(Archaea_Risk$tax_table, Domain == "d__Archaea")
Archaea_Risk$tidy_dataset()
Archaea_Risk$cal_abund()

plots_D <- generate_volcano_plots(Archaea_Risk, comparisons_risk, "Risk1", 
                                  use_optimized_labels = FALSE,
                                  color_map = risk_colors)

plot_D <- grid.arrange(grobs = plots_D, ncol = 3, nrow = 1)

# ====================
# COMBINE ALL 4 PANELS INTO A4 PORTRAIT
# ====================
cat("\n=== Combining all 4 panels into A4 portrait ===\n")

# Create combined grobs for each section (3 plots in a row)
grob_A <- arrangeGrob(grobs = plots_A, ncol = 3, nrow = 1)
grob_B <- arrangeGrob(grobs = plots_B, ncol = 3, nrow = 1)
grob_C <- arrangeGrob(grobs = plots_C, ncol = 3, nrow = 1)
grob_D <- arrangeGrob(grobs = plots_D, ncol = 3, nrow = 1)

# Create panel labels as separate text grobs
label_A <- textGrob("A. Plant - Bacteria", x = 0.02, y = 0.98, 
                    just = c("left", "top"),
                    gp = gpar(fontsize = 14, fontface = "bold", col = "black"))
label_B <- textGrob("B. Risk - Bacteria", x = 0.02, y = 0.98, 
                    just = c("left", "top"),
                    gp = gpar(fontsize = 14, fontface = "bold", col = "black"))
label_C <- textGrob("C. Plant - Archaea", x = 0.02, y = 0.98, 
                    just = c("left", "top"),
                    gp = gpar(fontsize = 14, fontface = "bold", col = "black"))
label_D <- textGrob("D. Risk - Archaea", x = 0.02, y = 0.98, 
                    just = c("left", "top"),
                    gp = gpar(fontsize = 14, fontface = "bold", col = "black"))

# Combine labels with plots using gTree
panel_A <- gTree(children = gList(grob_A, label_A))
panel_B <- gTree(children = gList(grob_B, label_B))
panel_C <- gTree(children = gList(grob_C, label_C))
panel_D <- gTree(children = gList(grob_D, label_D))

# Combine into 4 rows × 1 column on A4 portrait (210mm × 297mm)
final_plot <- arrangeGrob(
  panel_A,
  panel_B,
  panel_C,
  panel_D,
  ncol = 1,
  nrow = 4,
  heights = c(1, 1, 1, 1)
)

# Save final combined plot
ggsave("Combined_4panels_A4_portrait.png", 
       plot = final_plot, 
       width = 210, 
       height = 297, 
       units = "mm", 
       dpi = 600, 
       bg = "white")

ggsave("Combined_4panels_A4_portrait.pdf", 
       plot = final_plot, 
       width = 210, 
       height = 297, 
       units = "mm", 
       device = cairo_pdf)

# Or use grid.draw to display and save
png("Combined_4panels_A4_portrait.png", 
    width = 210, height = 297, units = "mm", res = 600)
grid.draw(final_plot)
dev.off()

pdf("Combined_4panels_A4_portrait.pdf", 
    width = 210/25.4, height = 297/25.4)
grid.draw(final_plot)
dev.off()

cat("\n========================================\n")
cat("✓ ALL DONE!\n")
cat("========================================\n")
cat("Generated plots with unified styling:\n")
cat("  - All points: Triangle shape (shape 24)\n")
cat("  - Plant colors: Grass=绿色, Shrub=橘色, Tree=紫色\n")
cat("  - Risk colors: Low=绿色, Moderate=橘色, High=紫色\n")
cat("\n  A. Plant - Bacteria (optimized 16S labels)\n")
cat("  B. Risk - Bacteria (optimized 16S labels)\n")
cat("  C. Plant - Archaea (full taxonomic labels)\n")
cat("  D. Risk - Archaea (full taxonomic labels)\n")
cat("\nLayout: 4 rows × 1 column on A4 portrait (210mm × 297mm)\n")
cat("\nFiles saved:\n")
cat("  - Combined_4panels_A4_portrait.png (600 DPI)\n")
cat("  - Combined_4panels_A4_portrait.pdf\n")
cat("========================================\n")
# ========================================
#提取显著差异的物种#####
# =================================================
# 完整代码：生成4张A5火山图并合并为A4竖版 + 导出显著差异物种
# 统一使用上三角形状 (24，21，24)，统一配色方案
# A. Plant - Bacteria
# B. Risk - Bacteria
# C. Plant - Archaea
# D. Risk - Archaea
# =================================================

# 1. Load necessary libraries ####
library(microeco)
library(ggplot2)
library(ggrepel)
library(gridExtra)
library(grid)
library(openxlsx)  # 用于导出Excel

# 2. Define the enhanced plotting function ####
plot_volcano_label <- function(trans_diff_obj, base, other, 
                               padj_thresh = 0.05, lfc_thresh = 0.3,
                               top_n = 10, show_all_sig = FALSE,
                               point_size = 1.8, alpha = 0.7, font_size = 2.5,
                               use_optimized_labels = TRUE,
                               base_color = NULL, other_color = NULL) {
  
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
  # sign fix 20261230: reference level is the alphabetically first group name.
  # Plant titles put the alphabetically later name on the left (base > other): lfc > 0 = base, unchanged.
  # CSAI titles put the alphabetically earlier name on the left (base < other): lfc > 0 = other.
  pos_label <- if (base < other) down_label else up_label
  neg_label <- if (base < other) up_label else down_label
  res$Significance[res$P.adj < padj_thresh & res$lfc > lfc_thresh] <- pos_label
  res$Significance[res$P.adj < padj_thresh & res$lfc < -lfc_thresh] <- neg_label
  
  up_count <- sum(res$Significance == up_label, na.rm = TRUE)
  down_count <- sum(res$Significance == down_label, na.rm = TRUE)
  
  # Optimized function for 16S taxa labeling (for Bacteria)
  extract_best_taxa_label <- function(taxa_string) {
    taxa_string <- trimws(taxa_string)
    genus_match <- regmatches(taxa_string, regexpr("g__[^|;]+", taxa_string))
    family_match <- regmatches(taxa_string, regexpr("f__[^|;]+", taxa_string))
    order_match <- regmatches(taxa_string, regexpr("o__[^|;]+", taxa_string))
    
    if (length(genus_match) > 0) {
      genus <- sub("g__", "", genus_match)
      if (nchar(genus) > 0 && 
          !grepl("uncultured|unclassified|unidentified|unknown|Incertae", genus, ignore.case = TRUE)) {
        return(genus)
      }
    }
    
    if (length(family_match) > 0) {
      family <- sub("f__", "", family_match)
      if (nchar(family) > 0 && 
          !grepl("uncultured|unclassified|unidentified|unknown|Incertae", family, ignore.case = TRUE)) {
        return(paste0(family, " (f)"))
      }
    }
    
    if (length(order_match) > 0) {
      order <- sub("o__", "", order_match)
      if (nchar(order) > 0 && 
          !grepl("uncultured|unclassified|unidentified|unknown|Incertae", order, ignore.case = TRUE)) {
        return(paste0(order, " (o)"))
      }
    }
    
    return(substr(taxa_string, 1, 20))
  }
  
  # Prepare labels for top taxa
  res$label <- ""
  sig_res <- res[res$Significance != ns_label, ]
  if (nrow(sig_res) > 0) {
    if (show_all_sig) {
      if (use_optimized_labels) {
        res$label[res$Significance != ns_label] <- sapply(res$Taxa[res$Significance != ns_label], 
                                                          extract_best_taxa_label)
      } else {
        res$label[res$Significance != ns_label] <- res$Taxa[res$Significance != ns_label]
      }
    } else {
      up_sig <- sig_res[sig_res$Significance == up_label, ]
      down_sig <- sig_res[sig_res$Significance == down_label, ]
      n_per_group <- ceiling(top_n / 2)
      
      top_up <- data.frame()
      top_down <- data.frame()
      
      if (nrow(up_sig) > 0) {
        up_sig <- up_sig[order(abs(up_sig$lfc), decreasing = TRUE), ]
        up_sig <- up_sig[!duplicated(up_sig$Taxa), ]
        top_up <- head(up_sig, min(n_per_group, nrow(up_sig)))
      }
      
      if (nrow(down_sig) > 0) {
        down_sig <- down_sig[order(abs(down_sig$lfc), decreasing = TRUE), ]
        down_sig <- down_sig[!duplicated(down_sig$Taxa), ]
        top_down <- head(down_sig, min(n_per_group, nrow(down_sig)))
      }
      
      top_taxa <- rbind(top_up, top_down)
      
      if (nrow(top_taxa) > 0) {
        if (use_optimized_labels) {
          res$label[match(top_taxa$Taxa, res$Taxa)] <- sapply(top_taxa$Taxa, extract_best_taxa_label)
        } else {
          res$label[match(top_taxa$Taxa, res$Taxa)] <- top_taxa$Taxa
        }
      }
    }
  }
  
  # 使用上三角形状 (24，21，24)
  shape_values <- c(24, 21, 24)  # 全部使用上三角
  fill_values <- c(base_color, "#CCCCCC", other_color)
  color_values <- c(base_color, "#666666", other_color)
  names(shape_values) <- names(fill_values) <- names(color_values) <- 
    c(up_label, ns_label, down_label)
  
  # Create enhanced ggplot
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

# 3. Function to extract significant taxa ####
extract_best_taxa_label_simple <- function(taxa_string) {
  taxa_string <- trimws(taxa_string)
  genus_match <- regmatches(taxa_string, regexpr("g__[^|;]+", taxa_string))
  family_match <- regmatches(taxa_string, regexpr("f__[^|;]+", taxa_string))
  order_match <- regmatches(taxa_string, regexpr("o__[^|;]+", taxa_string))
  
  if (length(genus_match) > 0) {
    genus <- sub("g__", "", genus_match)
    if (nchar(genus) > 0 && 
        !grepl("uncultured|unclassified|unidentified|unknown|Incertae", genus, ignore.case = TRUE)) {
      return(genus)
    }
  }
  
  if (length(family_match) > 0) {
    family <- sub("f__", "", family_match)
    if (nchar(family) > 0 && 
        !grepl("uncultured|unclassified|unidentified|unknown|Incertae", family, ignore.case = TRUE)) {
      return(paste0(family, " (f)"))
    }
  }
  
  if (length(order_match) > 0) {
    order <- sub("o__", "", order_match)
    if (nchar(order) > 0 && 
        !grepl("uncultured|unclassified|unidentified|unknown|Incertae", order, ignore.case = TRUE)) {
      return(paste0(order, " (o)"))
    }
  }
  
  return(substr(taxa_string, 1, 30))
}

extract_significant_taxa <- function(trans_diff_obj, comparison_name, 
                                     base_name, other_name,
                                     padj_thresh = 0.05, lfc_thresh = 0.3,
                                     use_optimized_labels = TRUE) {
  
  res <- trans_diff_obj$res_diff
  res <- subset(res, !is.na(P.adj) & !is.na(lfc) & Factors != "(Intercept)")
  
  # 筛选显著差异的物种
  sig_taxa <- res[res$P.adj < padj_thresh & abs(res$lfc) > lfc_thresh, ]
  
  if (nrow(sig_taxa) > 0) {
    # 添加方向标签
    # sign fix 20261230: reference level is the alphabetically first group name.
    # Plant: base_name > other_name, lfc > 0 = base_name (unchanged). CSAI: base_name < other_name, lfc > 0 = other_name.
    pos_name <- if (base_name < other_name) other_name else base_name
    neg_name <- if (base_name < other_name) base_name else other_name
    sig_taxa$Direction <- ifelse(sig_taxa$lfc > 0,
                                 paste("Enriched_in", pos_name, sep = "_"),
                                 paste("Enriched_in", neg_name, sep = "_"))
    
    # 添加简化名称
    if (use_optimized_labels) {
      sig_taxa$Simplified_Name <- sapply(sig_taxa$Taxa, extract_best_taxa_label_simple)
    } else {
      sig_taxa$Simplified_Name <- sig_taxa$Taxa
    }
    
    # 选择关键列（使用实际的列名 'p' 而不是 'P.unadj'）
    sig_taxa_clean <- sig_taxa[, c("Taxa", "lfc", "p", "P.adj", "Direction", "Simplified_Name")]
    
    # 重命名列以保持一致性
    colnames(sig_taxa_clean)[colnames(sig_taxa_clean) == "p"] <- "P.unadj"
    
    # 按照|lfc|降序排列
    sig_taxa_clean <- sig_taxa_clean[order(abs(sig_taxa_clean$lfc), decreasing = TRUE), ]
    
    # 添加比较名称
    sig_taxa_clean$Comparison <- comparison_name
    
    # 重新排列列顺序
    sig_taxa_clean <- sig_taxa_clean[, c("Comparison", "Taxa", "Simplified_Name", "lfc", "P.unadj", "P.adj", "Direction")]
    
    return(sig_taxa_clean)
  } else {
    return(NULL)
  }
}

# 4. Function to generate volcano plots for comparisons ####
generate_volcano_plots <- function(dataset, comparisons, group_var, 
                                   use_optimized_labels = TRUE,
                                   color_map = NULL) {
  plot_list <- list()
  
  for (comp in comparisons) {
    mt_temp <- dataset$clone()
    mt_temp$sample_table <- mt_temp$sample_table[mt_temp$sample_table[[group_var]] %in% comp, ]
    mt_temp$otu_table <- mt_temp$otu_table[, rownames(mt_temp$sample_table)]
    
    t_result <- trans_diff$new(
      dataset = mt_temp,
      method = "ancombc2",
      group = group_var,
      taxa_level = "Genus",
      filter_thres = 0.0000001
    )
    
    base <- comp[1]
    other <- comp[2]
    
    # 从颜色映射中获取对应颜色
    base_color <- if (!is.null(color_map)) color_map[[base]] else "#E64B35"
    other_color <- if (!is.null(color_map)) color_map[[other]] else "#4DBBD5"
    
    plot_list[[paste(comp[1], comp[2], sep = "_vs_")]] <- 
      plot_volcano_label(t_result, base, other, 
                         padj_thresh = 0.05, lfc_thresh = 0.3, 
                         top_n = 10, use_optimized_labels = use_optimized_labels,
                         base_color = base_color, other_color = other_color)
  }
  
  return(plot_list)
}

# 5. 定义颜色映射 ####
# Plant: Grass 绿色, Shrub 橘色, Tree 紫色
plant_colors <- list(
  "Tree" = "#9370DB",      # 紫色
  "Shrub" = "#FF8C00",     # 橘色
  "Grass" = "#32CD32"      # 绿色
)

# Risk: Low 绿色, Moderate 橘色, High 紫色
risk_colors <- list(
  "1.Low.risk" = "#32CD32",       # 绿色
  "2.Moderate.risk" = "#FF8C00",  # 橘色
  "3.High.risk" = "#9370DB"       # 紫色
)

# 6. 定义比较组合 ####
comparisons_plant <- list(
  c("Tree", "Shrub"),
  c("Tree", "Grass"),
  c("Shrub", "Grass")
)

comparisons_risk <- list(
  c("1.Low.risk", "2.Moderate.risk"), 
  c("2.Moderate.risk", "3.High.risk"), 
  c("1.Low.risk", "3.High.risk")
)

# 创建一个列表来存储所有显著差异物种
all_sig_taxa <- list()

# ====================
# SECTION A: Plant - Bacteria
# ====================
cat("\n=== Generating A: Plant - Bacteria ===\n")
Bacteria_Plant <- clone(mt)
Bacteria_Plant$tax_table <- subset(Bacteria_Plant$tax_table, Domain == "d__Bacteria")
Bacteria_Plant$tidy_dataset()
Bacteria_Plant$cal_abund()

plots_A <- generate_volcano_plots(Bacteria_Plant, comparisons_plant, "Plant", 
                                  use_optimized_labels = TRUE,
                                  color_map = plant_colors)

# 提取显著差异物种
cat("  Extracting significant taxa...\n")
for (comp in comparisons_plant) {
  mt_temp <- Bacteria_Plant$clone()
  mt_temp$sample_table <- mt_temp$sample_table[mt_temp$sample_table[["Plant"]] %in% comp, ]
  mt_temp$otu_table <- mt_temp$otu_table[, rownames(mt_temp$sample_table)]
  
  t_result <- trans_diff$new(
    dataset = mt_temp,
    method = "ancombc2",
    group = "Plant",
    taxa_level = "Genus",
    filter_thres = 0.0000001
  )
  
  comp_name <- paste("A_Plant_Bacteria:", comp[1], "vs", comp[2])
  sig_df <- extract_significant_taxa(t_result, comp_name, comp[1], comp[2], 
                                     use_optimized_labels = TRUE)
  
  if (!is.null(sig_df)) {
    all_sig_taxa[[comp_name]] <- sig_df
    cat("    -", comp_name, ":", nrow(sig_df), "significant taxa\n")
  } else {
    cat("    -", comp_name, ": No significant taxa\n")
  }
}

plot_A <- grid.arrange(grobs = plots_A, ncol = 3, nrow = 1)

# ====================
# SECTION B: Risk - Bacteria
# ====================
cat("\n=== Generating B: Risk - Bacteria ===\n")
Bacteria_Risk <- clone(mt)
Bacteria_Risk$tax_table <- subset(Bacteria_Risk$tax_table, Domain == "d__Bacteria")
Bacteria_Risk$tidy_dataset()
Bacteria_Risk$cal_abund()

plots_B <- generate_volcano_plots(Bacteria_Risk, comparisons_risk, "Risk1", 
                                  use_optimized_labels = TRUE,
                                  color_map = risk_colors)

# 提取显著差异物种
cat("  Extracting significant taxa...\n")
for (comp in comparisons_risk) {
  mt_temp <- Bacteria_Risk$clone()
  mt_temp$sample_table <- mt_temp$sample_table[mt_temp$sample_table[["Risk1"]] %in% comp, ]
  mt_temp$otu_table <- mt_temp$otu_table[, rownames(mt_temp$sample_table)]
  
  t_result <- trans_diff$new(
    dataset = mt_temp,
    method = "ancombc2",
    group = "Risk1",
    taxa_level = "Genus",
    filter_thres = 0.0000001
  )
  
  comp_name <- paste("B_Risk_Bacteria:", comp[1], "vs", comp[2])
  sig_df <- extract_significant_taxa(t_result, comp_name, comp[1], comp[2],
                                     use_optimized_labels = TRUE)
  
  if (!is.null(sig_df)) {
    all_sig_taxa[[comp_name]] <- sig_df
    cat("    -", comp_name, ":", nrow(sig_df), "significant taxa\n")
  } else {
    cat("    -", comp_name, ": No significant taxa\n")
  }
}

plot_B <- grid.arrange(grobs = plots_B, ncol = 3, nrow = 1)

# ====================
# SECTION C: Plant - Archaea
# ====================
cat("\n=== Generating C: Plant - Archaea ===\n")
Archaea_Plant <- clone(mt)
Archaea_Plant$tax_table <- subset(Archaea_Plant$tax_table, Domain == "d__Archaea")
Archaea_Plant$tidy_dataset()
Archaea_Plant$cal_abund()

plots_C <- generate_volcano_plots(Archaea_Plant, comparisons_plant, "Plant", 
                                  use_optimized_labels = FALSE,
                                  color_map = plant_colors)

# 提取显著差异物种
cat("  Extracting significant taxa...\n")
for (comp in comparisons_plant) {
  mt_temp <- Archaea_Plant$clone()
  mt_temp$sample_table <- mt_temp$sample_table[mt_temp$sample_table[["Plant"]] %in% comp, ]
  mt_temp$otu_table <- mt_temp$otu_table[, rownames(mt_temp$sample_table)]
  
  t_result <- trans_diff$new(
    dataset = mt_temp,
    method = "ancombc2",
    group = "Plant",
    taxa_level = "Genus",
    filter_thres = 0.0000001
  )
  
  comp_name <- paste("C_Plant_Archaea:", comp[1], "vs", comp[2])
  sig_df <- extract_significant_taxa(t_result, comp_name, comp[1], comp[2],
                                     use_optimized_labels = FALSE)
  
  if (!is.null(sig_df)) {
    all_sig_taxa[[comp_name]] <- sig_df
    cat("    -", comp_name, ":", nrow(sig_df), "significant taxa\n")
  } else {
    cat("    -", comp_name, ": No significant taxa\n")
  }
}

plot_C <- grid.arrange(grobs = plots_C, ncol = 3, nrow = 1)

# ====================
# SECTION D: Risk - Archaea
# ====================
cat("\n=== Generating D: Risk - Archaea ===\n")
Archaea_Risk <- clone(mt)
Archaea_Risk$tax_table <- subset(Archaea_Risk$tax_table, Domain == "d__Archaea")
Archaea_Risk$tidy_dataset()
Archaea_Risk$cal_abund()

plots_D <- generate_volcano_plots(Archaea_Risk, comparisons_risk, "Risk1", 
                                  use_optimized_labels = FALSE,
                                  color_map = risk_colors)

# 提取显著差异物种
cat("  Extracting significant taxa...\n")
for (comp in comparisons_risk) {
  mt_temp <- Archaea_Risk$clone()
  mt_temp$sample_table <- mt_temp$sample_table[mt_temp$sample_table[["Risk1"]] %in% comp, ]
  mt_temp$otu_table <- mt_temp$otu_table[, rownames(mt_temp$sample_table)]
  
  t_result <- trans_diff$new(
    dataset = mt_temp,
    method = "ancombc2",
    group = "Risk1",
    taxa_level = "Genus",
    filter_thres = 0.0000001
  )
  
  comp_name <- paste("D_Risk_Archaea:", comp[1], "vs", comp[2])
  sig_df <- extract_significant_taxa(t_result, comp_name, comp[1], comp[2],
                                     use_optimized_labels = FALSE)
  
  if (!is.null(sig_df)) {
    all_sig_taxa[[comp_name]] <- sig_df
    cat("    -", comp_name, ":", nrow(sig_df), "significant taxa\n")
  } else {
    cat("    -", comp_name, ": No significant taxa\n")
  }
}

plot_D <- grid.arrange(grobs = plots_D, ncol = 3, nrow = 1)

# ====================
# COMBINE ALL 4 PANELS INTO A4 PORTRAIT
# ====================
cat("\n=== Combining all 4 panels into A4 portrait ===\n")

# Create combined grobs for each section (3 plots in a row)
grob_A <- arrangeGrob(grobs = plots_A, ncol = 3, nrow = 1)
grob_B <- arrangeGrob(grobs = plots_B, ncol = 3, nrow = 1)
grob_C <- arrangeGrob(grobs = plots_C, ncol = 3, nrow = 1)
grob_D <- arrangeGrob(grobs = plots_D, ncol = 3, nrow = 1)

# Create panel labels as separate text grobs
label_A <- textGrob("A. Plant - Bacteria", x = 0.02, y = 0.98, 
                    just = c("left", "top"),
                    gp = gpar(fontsize = 14, fontface = "bold", col = "black"))
label_B <- textGrob("B. Risk - Bacteria", x = 0.02, y = 0.98, 
                    just = c("left", "top"),
                    gp = gpar(fontsize = 14, fontface = "bold", col = "black"))
label_C <- textGrob("C. Plant - Archaea", x = 0.02, y = 0.98, 
                    just = c("left", "top"),
                    gp = gpar(fontsize = 14, fontface = "bold", col = "black"))
label_D <- textGrob("D. Risk - Archaea", x = 0.02, y = 0.98, 
                    just = c("left", "top"),
                    gp = gpar(fontsize = 14, fontface = "bold", col = "black"))

# Combine labels with plots using gTree
panel_A <- gTree(children = gList(grob_A, label_A))
panel_B <- gTree(children = gList(grob_B, label_B))
panel_C <- gTree(children = gList(grob_C, label_C))
panel_D <- gTree(children = gList(grob_D, label_D))

# Combine into 4 rows × 1 column on A4 portrait (210mm × 297mm)
final_plot <- arrangeGrob(
  panel_A,
  panel_B,
  panel_C,
  panel_D,
  ncol = 1,
  nrow = 4,
  heights = c(1, 1, 1, 1)
)

# Save final combined plot
ggsave("Combined_4panels_A4_portrait.png", 
       plot = final_plot, 
       width = 210, 
       height = 297, 
       units = "mm", 
       dpi = 600, 
       bg = "white")

ggsave("Combined_4panels_A4_portrait.pdf", 
       plot = final_plot, 
       width = 210, 
       height = 297, 
       units = "mm", 
       device = cairo_pdf)

cat("  ✓ Plots saved!\n")

# ====================
# FUNCTION TO CLASSIFY ANNOTATION STATUS
# ====================
classify_annotation_status <- function(taxa_string) {
  # 检查是否有属水平注释
  if (grepl("g__[^|;]+", taxa_string)) {
    genus <- sub(".*g__([^|;]+).*", "\\1", taxa_string)
    if (nchar(genus) > 0 && 
        !grepl("uncultured|unclassified|unidentified|unknown|Incertae", genus, ignore.case = TRUE)) {
      return("Genus_annotated")
    }
  }
  
  # 检查是否有科水平注释
  if (grepl("f__[^|;]+", taxa_string)) {
    family <- sub(".*f__([^|;]+).*", "\\1", taxa_string)
    if (nchar(family) > 0 && 
        !grepl("uncultured|unclassified|unidentified|unknown|Incertae", family, ignore.case = TRUE)) {
      return("Family_annotated")
    }
  }
  
  # 检查是否有目水平注释
  if (grepl("o__[^|;]+", taxa_string)) {
    order <- sub(".*o__([^|;]+).*", "\\1", taxa_string)
    if (nchar(order) > 0 && 
        !grepl("uncultured|unclassified|unidentified|unknown|Incertae", order, ignore.case = TRUE)) {
      return("Order_annotated")
    }
  }
  
  # 检查是否有纲水平注释
  if (grepl("c__[^|;]+", taxa_string)) {
    class <- sub(".*c__([^|;]+).*", "\\1", taxa_string)
    if (nchar(class) > 0 && 
        !grepl("uncultured|unclassified|unidentified|unknown|Incertae", class, ignore.case = TRUE)) {
      return("Class_annotated")
    }
  }
  
  # 检查是否有门水平注释
  if (grepl("p__[^|;]+", taxa_string)) {
    phylum <- sub(".*p__([^|;]+).*", "\\1", taxa_string)
    if (nchar(phylum) > 0 && 
        !grepl("uncultured|unclassified|unidentified|unknown|Incertae", phylum, ignore.case = TRUE)) {
      return("Phylum_annotated")
    }
  }
  
  return("Unannotated")
}

# ====================
# EXPORT SIGNIFICANT TAXA
# ====================
cat("\n=== Exporting significant taxa ===\n")

if (length(all_sig_taxa) > 0) {
  # 合并所有显著差异物种到一个数据框
  all_sig_combined <- do.call(rbind, all_sig_taxa)
  rownames(all_sig_combined) <- NULL
  
  # 添加注释状态分类
  all_sig_combined$Annotation_Status <- sapply(all_sig_combined$Taxa, classify_annotation_status)
  
  # 创建一个Excel工作簿
  wb <- createWorkbook()
  
  # 1. 添加注释状态统计表
  annotation_summary <- data.frame(
    Panel = character(),
    Comparison = character(),
    Total_Significant = integer(),
    Genus_annotated = integer(),
    Family_annotated = integer(),
    Order_annotated = integer(),
    Class_annotated = integer(),
    Phylum_annotated = integer(),
    Unannotated = integer(),
    Percent_Genus = numeric(),
    Percent_Annotated = numeric(),
    stringsAsFactors = FALSE
  )
  
  for (comp_name in names(all_sig_taxa)) {
    df <- all_sig_taxa[[comp_name]]
    panel <- strsplit(comp_name, ":")[[1]][1]
    comparison <- trimws(strsplit(comp_name, ":")[[1]][2])
    
    # 添加注释状态
    df$Annotation_Status <- sapply(df$Taxa, classify_annotation_status)
    all_sig_taxa[[comp_name]] <- df  # 更新列表中的数据
    
    # 统计各类别数量
    n_genus <- sum(df$Annotation_Status == "Genus_annotated", na.rm = TRUE)
    n_family <- sum(df$Annotation_Status == "Family_annotated", na.rm = TRUE)
    n_order <- sum(df$Annotation_Status == "Order_annotated", na.rm = TRUE)
    n_class <- sum(df$Annotation_Status == "Class_annotated", na.rm = TRUE)
    n_phylum <- sum(df$Annotation_Status == "Phylum_annotated", na.rm = TRUE)
    n_unannot <- sum(df$Annotation_Status == "Unannotated", na.rm = TRUE)
    n_total <- nrow(df)
    
    # 计算百分比
    pct_genus <- round(n_genus / n_total * 100, 1)
    pct_annotated <- round((n_total - n_unannot) / n_total * 100, 1)
    
    annotation_summary <- rbind(annotation_summary, data.frame(
      Panel = panel,
      Comparison = comparison,
      Total_Significant = n_total,
      Genus_annotated = n_genus,
      Family_annotated = n_family,
      Order_annotated = n_order,
      Class_annotated = n_class,
      Phylum_annotated = n_phylum,
      Unannotated = n_unannot,
      Percent_Genus = pct_genus,
      Percent_Annotated = pct_annotated,
      stringsAsFactors = FALSE
    ))
  }
  
  addWorksheet(wb, "Annotation_Summary")
  writeData(wb, "Annotation_Summary", annotation_summary, rowNames = FALSE)
  
  # 2. 添加汇总统计表（原有的）
  summary_stats <- data.frame(
    Panel = character(),
    Comparison = character(),
    Total_Significant = integer(),
    Enriched_in_Base = integer(),
    Enriched_in_Other = integer(),
    stringsAsFactors = FALSE
  )
  
  for (comp_name in names(all_sig_taxa)) {
    df <- all_sig_taxa[[comp_name]]
    panel <- strsplit(comp_name, ":")[[1]][1]
    comparison <- trimws(strsplit(comp_name, ":")[[1]][2])
    
    # 提取基础组和对照组名称
    direction_values <- unique(df$Direction)
    base_enriched <- grep("Enriched_in", direction_values, value = TRUE)
    
    n_base <- 0
    n_other <- 0
    
    if (length(base_enriched) >= 2) {
      n_base <- sum(df$Direction == base_enriched[1], na.rm = TRUE)
      n_other <- sum(df$Direction == base_enriched[2], na.rm = TRUE)
    } else if (length(base_enriched) == 1) {
      n_base <- sum(df$Direction == base_enriched[1], na.rm = TRUE)
      n_other <- nrow(df) - n_base
    }
    
    summary_stats <- rbind(summary_stats, data.frame(
      Panel = panel,
      Comparison = comparison,
      Total_Significant = nrow(df),
      Enriched_in_Base = n_base,
      Enriched_in_Other = n_other,
      stringsAsFactors = FALSE
    ))
  }
  
  addWorksheet(wb, "Summary_Statistics")
  writeData(wb, "Summary_Statistics", summary_stats, rowNames = FALSE)
  
  # 2. 添加所有显著物种汇总表
  addWorksheet(wb, "All_Significant_Taxa")
  writeData(wb, "All_Significant_Taxa", all_sig_combined, rowNames = FALSE)
  
  # 3. 为每个比较创建单独的工作表
  for (comp_name in names(all_sig_taxa)) {
    sheet_name <- gsub("[: ]", "_", comp_name)
    sheet_name <- gsub("__", "_", sheet_name)
    sheet_name <- substr(sheet_name, 1, 31)  # Excel工作表名称限制31字符
    
    addWorksheet(wb, sheet_name)
    writeData(wb, sheet_name, all_sig_taxa[[comp_name]], rowNames = FALSE)
  }
  
  # 保存Excel文件
  saveWorkbook(wb, "Significant_Taxa_Summary.xlsx", overwrite = TRUE)
  cat("  ✓ Excel file saved: Significant_Taxa_Summary.xlsx\n")
  
  # 也导出为CSV文件
  write.csv(all_sig_combined, "All_Significant_Taxa.csv", row.names = FALSE)
  cat("  ✓ CSV file saved: All_Significant_Taxa.csv\n")
  
  # 单独导出注释统计
  write.csv(annotation_summary, "Annotation_Statistics.csv", row.names = FALSE)
  cat("  ✓ Annotation statistics saved: Annotation_Statistics.csv\n")
  
  # 打印注释状态统计
  cat("\n========================================\n")
  cat("注释状态统计汇总:\n")
  cat("========================================\n")
  print(annotation_summary)
  cat("========================================\n")
  
  # 打印总体注释状态
  cat("\n总体注释状态:\n")
  cat("----------------------------------------\n")
  total_taxa <- nrow(all_sig_combined)
  n_genus_total <- sum(all_sig_combined$Annotation_Status == "Genus_annotated", na.rm = TRUE)
  n_family_total <- sum(all_sig_combined$Annotation_Status == "Family_annotated", na.rm = TRUE)
  n_order_total <- sum(all_sig_combined$Annotation_Status == "Order_annotated", na.rm = TRUE)
  n_class_total <- sum(all_sig_combined$Annotation_Status == "Class_annotated", na.rm = TRUE)
  n_phylum_total <- sum(all_sig_combined$Annotation_Status == "Phylum_annotated", na.rm = TRUE)
  n_unannot_total <- sum(all_sig_combined$Annotation_Status == "Unannotated", na.rm = TRUE)
  
  cat(sprintf("总显著差异物种数: %d\n", total_taxa))
  cat(sprintf("  - 属水平注释:   %3d (%.1f%%)\n", n_genus_total, n_genus_total/total_taxa*100))
  cat(sprintf("  - 科水平注释:   %3d (%.1f%%)\n", n_family_total, n_family_total/total_taxa*100))
  cat(sprintf("  - 目水平注释:   %3d (%.1f%%)\n", n_order_total, n_order_total/total_taxa*100))
  cat(sprintf("  - 纲水平注释:   %3d (%.1f%%)\n", n_class_total, n_class_total/total_taxa*100))
  cat(sprintf("  - 门水平注释:   %3d (%.1f%%)\n", n_phylum_total, n_phylum_total/total_taxa*100))
  cat(sprintf("  - 未注释:       %3d (%.1f%%)\n", n_unannot_total, n_unannot_total/total_taxa*100))
  cat(sprintf("  - 总注释率:     %.1f%%\n", (total_taxa - n_unannot_total)/total_taxa*100))
  cat("========================================\n")
  
  # 打印原有的显著差异统计
  cat("\n显著差异物种统计汇总:\n")
  cat("========================================\n")
  print(summary_stats)
  cat("========================================\n")
  
} else {
  cat("  ! No significant taxa found in any comparison.\n")
}

# ====================
# FINAL SUMMARY
# ====================
cat("\n========================================\n")
cat("✓ ALL DONE!\n")
cat("========================================\n")
cat("Generated plots with unified styling:\n")
cat("  - All points: Triangle shape (shape 24)\n")
cat("  - Plant colors: Grass=绿色, Shrub=橘色, Tree=紫色\n")
cat("  - Risk colors: Low=绿色, Moderate=橘色, High=紫色\n")
cat("\n  A. Plant - Bacteria (optimized 16S labels)\n")
cat("  B. Risk - Bacteria (optimized 16S labels)\n")
cat("  C. Plant - Archaea (full taxonomic labels)\n")
cat("  D. Risk - Archaea (full taxonomic labels)\n")
cat("\nLayout: 4 rows × 1 column on A4 portrait (210mm × 297mm)\n")
cat("\nFiles saved:\n")
cat("  - Combined_4panels_A4_portrait.png (600 DPI)\n")
cat("  - Combined_4panels_A4_portrait.pdf\n")
if (length(all_sig_taxa) > 0) {
  cat("  - Significant_Taxa_Summary.xlsx (多工作表,含注释状态)\n")
  cat("  - All_Significant_Taxa.csv (合并表格,含注释状态)\n")
  cat("  - Annotation_Statistics.csv (注释统计汇总)\n")
}
cat("========================================\n")
# ========================================
#显著性表统计培养和未培养的物种按照界门纲目科属种####
Sig <- read.csv("All_Significant_Taxa.csv")       # 显著性统计
str(Sig)
library(dplyr)
library(tidyr)

# 1. 拆分分类层级
Sig2 <- Sig %>%
  separate(Taxa, into = c("Domain","Phylum","Class","Order","Family","Genus"), sep = "\\|", remove = FALSE)

# 2. 添加每个层级的注释状态
Sig2 <- Sig2 %>%
  mutate(
    Domain_Annotated = ifelse(grepl("d__$", Domain), "Unannotated", "Annotated"),
    Phylum_Annotated = ifelse(grepl("p__$", Phylum), "Unannotated", "Annotated"),
    Class_Annotated  = ifelse(grepl("c__$", Class), "Unannotated", "Annotated"),
    Order_Annotated  = ifelse(grepl("o__$", Order), "Unannotated", "Annotated"),
    Family_Annotated = ifelse(grepl("f__$", Family), "Unannotated", "Annotated"),
    Genus_Annotated  = ifelse(grepl("g__$", Genus), "Unannotated", "Annotated")
  )

# 3. 保存带注释信息的表格
write.csv(Sig2, "All_Significant_Taxa_Annotated.csv", row.names = FALSE)

# 4. 统计每个层级的已注释/未注释数量
annot_summary <- data.frame(
  Level = c("Domain","Phylum","Class","Order","Family","Genus"),
  Annotated = c(
    sum(Sig2$Domain_Annotated == "Annotated"),
    sum(Sig2$Phylum_Annotated == "Annotated"),
    sum(Sig2$Class_Annotated == "Annotated"),
    sum(Sig2$Order_Annotated == "Annotated"),
    sum(Sig2$Family_Annotated == "Annotated"),
    sum(Sig2$Genus_Annotated == "Annotated")
  ),
  Unannotated = c(
    sum(Sig2$Domain_Annotated == "Unannotated"),
    sum(Sig2$Phylum_Annotated == "Unannotated"),
    sum(Sig2$Class_Annotated == "Unannotated"),
    sum(Sig2$Order_Annotated == "Unannotated"),
    sum(Sig2$Family_Annotated == "Unannotated"),
    sum(Sig2$Genus_Annotated == "Unannotated")
  )
)

# 5. 保存 annot_summary
write.csv(annot_summary, "Annotation_Summary_by_Level.csv", row.names = FALSE)

cat("完成！两张表已保存：\n- All_Significant_Taxa_Annotated.csv\n- Annotation_Summary_by_Level.csv\n")

#
# 使用microeco内置的三元图功能
# A4竖版 4个面板 (4行1列)批量运行####
# ========================================
# 1. 加载必要的包 ####
library(microeco)
library(ggplot2)
library(gridExtra)
library(grid)

# 2. 定义增强的三元图绘制函数 ####
plot_enhanced_ternary <- function(dataset, group_var, taxa_level = "Genus", 
                                  ntaxa = 30, color_map = NULL,
                                  point_size = 3, point_alpha = 0.8) {
  
  # 创建trans_abund对象
  t_obj <- trans_abund$new(dataset = dataset, 
                           taxrank = taxa_level, 
                           ntaxa = ntaxa, 
                           groupmean = group_var)
  
  # 获取三个组的名称
  groups <- unique(dataset$sample_table[[group_var]])
  if (length(groups) != 3) {
    stop(paste("Group variable must have exactly 3 levels, found:", length(groups)))
  }
  
  # 使用内置的plot_tern方法生成基础图
  p <- t_obj$plot_tern(color_values = if(!is.null(color_map)) unlist(color_map[groups]) else NULL)
  
  # 增强图形样式
  p <- p + 
    theme_bw(base_size = 10) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 11),
      plot.subtitle = element_text(hjust = 0.5, color = "grey40", size = 8),
      legend.position = "right",
      legend.title = element_text(face = "bold", size = 9),
      legend.text = element_text(size = 8),
      legend.key.size = unit(0.7, "lines"),
      panel.grid.major = element_line(color = "grey85", linewidth = 0.3),
      panel.grid.minor = element_line(color = "grey92", linewidth = 0.2),
      plot.background = element_rect(fill = "white", color = NA),
      tern.axis.title.L = element_text(face = "bold", size = 10),
      tern.axis.title.R = element_text(face = "bold", size = 10),
      tern.axis.title.T = element_text(face = "bold", size = 10),
      tern.axis.text = element_text(size = 8)
    )
  
  return(p)
}

# 3. 定义颜色映射 ####
plant_colors <- list(
  "Tree" = "#9370DB",      # 紫色
  "Shrub" = "#FF8C00",     # 橘色
  "Grass" = "#32CD32"      # 绿色
)

risk_colors <- list(
  "1.Low.risk" = "#32CD32",       # 绿色
  "2.Moderate.risk" = "#FF8C00",  # 橘色
  "3.High.risk" = "#9370DB"       # 紫色
)

# ====================
# SECTION A: Plant - Bacteria
# ====================
cat("\n=== Generating A: Plant - Bacteria ===\n")
Bacteria_Plant <- clone(mt)
Bacteria_Plant$tax_table <- subset(Bacteria_Plant$tax_table, Domain == "d__Bacteria")
Bacteria_Plant$tidy_dataset()
Bacteria_Plant$cal_abund()

plot_A <- plot_enhanced_ternary(
  Bacteria_Plant, 
  group_var = "Plant", 
  taxa_level = "Genus",
  ntaxa = 30,
  color_map = plant_colors
)

# ====================
# SECTION B: Risk - Bacteria
# ====================
cat("\n=== Generating B: Risk - Bacteria ===\n")
Bacteria_Risk <- clone(mt)
Bacteria_Risk$tax_table <- subset(Bacteria_Risk$tax_table, Domain == "d__Bacteria")
Bacteria_Risk$tidy_dataset()
Bacteria_Risk$cal_abund()

plot_B <- plot_enhanced_ternary(
  Bacteria_Risk, 
  group_var = "Risk1", 
  taxa_level = "Genus",
  ntaxa = 30,
  color_map = risk_colors
)

# ====================
# SECTION C: Plant - Archaea
# ====================
cat("\n=== Generating C: Plant - Archaea ===\n")
Archaea_Plant <- clone(mt)
Archaea_Plant$tax_table <- subset(Archaea_Plant$tax_table, Domain == "d__Archaea")
Archaea_Plant$tidy_dataset()
Archaea_Plant$cal_abund()

plot_C <- plot_enhanced_ternary(
  Archaea_Plant, 
  group_var = "Plant", 
  taxa_level = "Genus",
  ntaxa = 20,
  color_map = plant_colors
)

# ====================
# SECTION D: Risk - Archaea
# ====================
cat("\n=== Generating D: Risk - Archaea ===\n")
Archaea_Risk <- clone(mt)
Archaea_Risk$tax_table <- subset(Archaea_Risk$tax_table, Domain == "d__Archaea")
Archaea_Risk$tidy_dataset()
Archaea_Risk$cal_abund()

plot_D <- plot_enhanced_ternary(
  Archaea_Risk, 
  group_var = "Risk1", 
  taxa_level = "Genus",
  ntaxa = 20,
  color_map = risk_colors
)

# ====================
# 组合成A4竖版
# ====================
cat("\n=== Combining all 4 panels into A4 portrait ===\n")

# 创建面板标签
label_A <- textGrob("A. Plant - Bacteria", x = 0.02, y = 0.98, 
                    just = c("left", "top"),
                    gp = gpar(fontsize = 14, fontface = "bold", col = "black"))
label_B <- textGrob("B. Risk - Bacteria", x = 0.02, y = 0.98, 
                    just = c("left", "top"),
                    gp = gpar(fontsize = 14, fontface = "bold", col = "black"))
label_C <- textGrob("C. Plant - Archaea", x = 0.02, y = 0.98, 
                    just = c("left", "top"),
                    gp = gpar(fontsize = 14, fontface = "bold", col = "black"))
label_D <- textGrob("D. Risk - Archaea", x = 0.02, y = 0.98, 
                    just = c("left", "top"),
                    gp = gpar(fontsize = 14, fontface = "bold", col = "black"))

# 转换为grob并添加标签
grob_A <- ggplotGrob(plot_A)
grob_B <- ggplotGrob(plot_B)
grob_C <- ggplotGrob(plot_C)
grob_D <- ggplotGrob(plot_D)

panel_A <- gTree(children = gList(grob_A, label_A))
panel_B <- gTree(children = gList(grob_B, label_B))
panel_C <- gTree(children = gList(grob_C, label_C))
panel_D <- gTree(children = gList(grob_D, label_D))

# 组合成4行1列
final_plot <- arrangeGrob(
  panel_A,
  panel_B,
  panel_C,
  panel_D,
  ncol = 1,
  nrow = 4,
  heights = c(1, 1, 1, 1)
)

# 保存图片
ggsave("Ternary_4panels_A4_portrait.png", 
       plot = final_plot, 
       width = 210, 
       height = 297, 
       units = "mm", 
       dpi = 600, 
       bg = "white")

ggsave("Ternary_4panels_A4_portrait.pdf", 
       plot = final_plot, 
       width = 210, 
       height = 297, 
       units = "mm", 
       device = cairo_pdf)

# 也可以单独保存每个面板
ggsave("A_Plant_Bacteria_ternary.pdf", plot = plot_A, 
       width = 180, height = 180, units = "mm", dpi = 600, bg = "white")
ggsave("B_Risk_Bacteria_ternary.pdf", plot = plot_B, 
       width = 180, height = 180, units = "mm", dpi = 600, bg = "white")
ggsave("C_Plant_Archaea_ternary.pdf", plot = plot_C, 
       width = 180, height = 180, units = "mm", dpi = 600, bg = "white")
ggsave("D_Risk_Archaea_ternary.pdf", plot = plot_D, 
       width = 180, height = 180, units = "mm", dpi = 600, bg = "white")

cat("\n========================================\n")
cat("✓ 三元图生成完成!\n")
cat("========================================\n")
cat("使用microeco内置的plot_tern()方法\n")
cat("  - 自动计算每个组的平均丰度\n")
cat("  - 显示top N taxa的分布模式\n")
cat("  - 点的位置表示在三组间的比例关系\n")
cat("\n配色方案:\n")
cat("  - Plant: Grass=绿色, Shrub=橘色, Tree=紫色\n")
cat("  - Risk: Low=绿色, Moderate=橘色, High=紫色\n")
cat("\n面板布局:\n")
cat("  A. Plant - Bacteria (top 30 genera)\n")
cat("  B. Risk - Bacteria (top 30 genera)\n")
cat("  C. Plant - Archaea (top 20 genera)\n")
cat("  D. Risk - Archaea (top 20 genera)\n")
cat("\nA4竖版: 4行 × 1列 (210mm × 297mm)\n")
cat("\n输出文件:\n")
cat("  - Ternary_4panels_A4_portrait.png (600 DPI)\n")
cat("  - Ternary_4panels_A4_portrait.pdf\n")
cat("  - A/B/C/D单独的PNG文件 (180mm × 180mm)\n")
cat("========================================\n")
#GD####
#数字离散化-这步已经在arcmap中完成，不需要重复进行####
#c("equal","natural","quantile","geometric","sd","manual")
#除去因变量外，自变量均需要离散化，分组不超过6个
# ==============================================================================
# Project: Geographical Detector Analysis (GD) - Complete Script
# Script: Factor, Interaction, and Risk Detection with Enhanced Visualization
# Date: 2026-01-28
#GD_complete_outline
#├─ 1_setup.R # 环境 & 包
#├─ 2_data.R # 数据 & 模型
#├─ 3_run_GD.R # GD 主模型
#├─ 4_export.R # 所有 CSV 输出
#├─ 5_plot_factor.R
#├─ 6_plot_interaction.R
#├─ 7_plot_risk.R
#├─ 8_summary.R
# Version: 2.2 - Complete Final Version
# ==============================================================================

# 1. Environment Setup ---------------------------------------------------------
# Install and load required packages
if (!require("GD")) install.packages("GD")
if (!require("ggplot2")) install.packages("ggplot2")
if (!require("reshape2")) install.packages("reshape2")
if (!require("gridExtra")) install.packages("gridExtra")

library(GD)
library(ggplot2)
library(reshape2)
library(gridExtra)

# Set working directory - CHANGE THIS TO YOUR PATH
setwd("D:/paper/PHD/20250114szuplantmicrobia/1.4GD")
getwd()

# 2. Data Preparation ----------------------------------------------------------
# Load data: Ensure your independent variables (X) are discretized (categorical)
gd_data <- read.csv("gd.csv", row.names = 1)
cat("\n=== Data Structure ===\n")
str(gd_data)
cat("\n=== First Few Rows ===\n")
print(head(gd_data))

# Define the model formula
# Shannon1 = Dependent Variable (Y), others = Independent Variables (X)
gd_formula <- Shannon1 ~ Building_h + DEM + Greenness + landsource + 
  landuse_ad + linedensit + population + Slope + transport

# 3. Model Execution -----------------------------------------------------------
# The gdm function performs factor, interaction, risk, and ecological detection
cat("\n=== Running Geographical Detector Model ===\n")
gd_results <- gdm(gd_formula, data = gd_data)

# View summary of q-statistics and p-values
cat("\n=== Model Summary ===\n")
print(summary(gd_results))

# 4. Result Export -------------------------------------------------------------
# Create output folders
cat("\n=== Creating Output Directories ===\n")
if(!dir.exists("GD_Results")) dir.create("GD_Results")
if(!dir.exists("GD_Results/Figures")) dir.create("GD_Results/Figures", recursive = TRUE)

# Extract results
factor_df <- as.data.frame(unclass(gd_results$Factor.detector))
interaction_df <- as.data.frame(unclass(gd_results$Interaction.detector))
risk_vars <- names(gd_results$Risk.mean)

# 4.1 Export Factor Detector
cat("\n=== Exporting Factor Detector Results ===\n")
write.csv(factor_df, "GD_Results/Factor_Detector.csv", row.names = TRUE)

# 4.2 Export Interaction Detector
cat("=== Exporting Interaction Detector Results ===\n")
write.csv(interaction_df, "GD_Results/Interaction_Detector.csv", row.names = TRUE)

# 4.3 Export Risk Mean for all variables
cat("=== Exporting Risk Mean Results ===\n")
for(var in risk_vars) {
  risk_df <- as.data.frame(unclass(gd_results$Risk.mean[[var]]))
  write.csv(risk_df, 
            paste0("GD_Results/Risk_Mean_", var, ".csv"), 
            row.names = TRUE)
}
cat("Exported Risk Mean for", length(risk_vars), "variables\n")

# 4.4 Export Ecological Detector (if available)
if(!is.null(gd_results$Ecological.detector)) {
  cat("=== Exporting Ecological Detector Results ===\n")
  eco_df <- as.data.frame(unclass(gd_results$Ecological.detector))
  write.csv(eco_df, "GD_Results/Ecological_Detector.csv", row.names = TRUE)
}

# 4.5 Export Interaction Summary Table
cat("=== Creating Interaction Summary Table ===\n")
summary_table <- interaction_df[, c("Interaction.var1", "Interaction.var2", 
                                    "Interaction.qv12", "Interaction.interaction")]
colnames(summary_table) <- c("Variable 1", "Variable 2", "Q-value (interaction)", "Interaction Type")
summary_table$`Q-value (var1)` <- interaction_df$Interaction.qv1
summary_table$`Q-value (var2)` <- interaction_df$Interaction.qv2
summary_table$`Interaction Gain` <- summary_table$`Q-value (interaction)` - 
  pmax(summary_table$`Q-value (var1)`, summary_table$`Q-value (var2)`)
summary_table <- summary_table[, c("Variable 1", "Variable 2", 
                                   "Q-value (var1)", "Q-value (var2)", 
                                   "Q-value (interaction)", "Interaction Gain",
                                   "Interaction Type")]
summary_table <- summary_table[order(summary_table$`Q-value (interaction)`, decreasing = TRUE), ]
write.csv(summary_table, "GD_Results/Interaction_Summary_Table.csv", row.names = FALSE)

# 5. Enhanced Visualization ----------------------------------------------------

cat("\n==============================================================================\n")
cat("=== CREATING VISUALIZATIONS ===\n")
cat("==============================================================================\n")

# 5.1 Save default GD package plots
cat("\n[1/7] Generating default GD package plots...\n")
png("GD_Results/Figures/GD_All_Plots.pdf", 
    width = 3000, height = 2000, res = 300)
plot(gd_results)
dev.off()
cat("✓ Saved: GD_All_Plots.pdf\n")

# 5.2 Custom Factor Detector Plot (Q-statistics)
cat("\n[2/7] Creating Factor Detector barplot...\n")

# Create clean data frame using correct column names
factor_df_plot <- data.frame(
  Variable = factor_df$Factor.variable,
  q_statistic = factor_df$Factor.qv,
  p_value = factor_df$Factor.sig,
  stringsAsFactors = FALSE
)

# Remove any NA rows
factor_df_plot <- factor_df_plot[complete.cases(factor_df_plot), ]

# Order by q-statistic
factor_df_plot <- factor_df_plot[order(factor_df_plot$q_statistic, decreasing = FALSE), ]
factor_df_plot$Variable <- factor(factor_df_plot$Variable, 
                                  levels = factor_df_plot$Variable)

# Create significance labels
factor_df_plot$Significance <- ifelse(factor_df_plot$p_value < 0.001, "***",
                                      ifelse(factor_df_plot$p_value < 0.01, "**",
                                             ifelse(factor_df_plot$p_value < 0.05, "*", "ns")))

# Create the plot
p1 <- ggplot(factor_df_plot, aes(x = Variable, y = q_statistic, fill = Significance)) +
  geom_bar(stat = "identity") +
  geom_text(aes(label = sprintf("%.3f", q_statistic)), 
            hjust = -0.1, size = 3) +
  scale_fill_manual(values = c("***" = "#D55E00", "**" = "#E69F00", 
                               "*" = "#56B4E9", "ns" = "#999999"),
                    breaks = c("***", "**", "*", "ns"),
                    labels = c("p < 0.001", "p < 0.01", "p < 0.05", "Not significant")) +
  coord_flip() +
  labs(title = "Factor Detector: Explanatory Power (Q-statistic)",
       subtitle = "Contribution of each factor to Shannon diversity",
       x = "Variables",
       y = "Q-statistic",
       fill = "Significance") +
  ylim(0, max(factor_df_plot$q_statistic) * 1.15) +
  theme_minimal() +
  theme(plot.title = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(size = 11),
        axis.title = element_text(face = "bold"),
        legend.position = "bottom")

ggsave("GD_Results/Figures/Factor_Detector_Barplot.pdf", 
       plot = p1, width = 10, height = 6, dpi = 300)
cat("✓ Saved: Factor_Detector_Barplot.pdf\n")

# 5.3 Interaction Detector Heatmaps (with Q-values)
cat("\n[3/7] Creating Interaction Detector heatmaps...\n")

# Create matrices for both interaction types and Q-values
vars <- unique(c(interaction_df$Interaction.var1, interaction_df$Interaction.var2))
n_vars <- length(vars)

# Initialize matrices
interaction_matrix <- matrix(NA, nrow = n_vars, ncol = n_vars,
                             dimnames = list(vars, vars))
qv_matrix <- matrix(NA, nrow = n_vars, ncol = n_vars,
                    dimnames = list(vars, vars))

# Fill matrices with interaction data
for(i in 1:nrow(interaction_df)) {
  var1 <- interaction_df$Interaction.var1[i]
  var2 <- interaction_df$Interaction.var2[i]
  interaction_type <- interaction_df$Interaction.interaction[i]
  qv12 <- interaction_df$Interaction.qv12[i]
  
  interaction_matrix[var1, var2] <- interaction_type
  interaction_matrix[var2, var1] <- interaction_type
  
  qv_matrix[var1, var2] <- qv12
  qv_matrix[var2, var1] <- qv12
}

# Add main effects on diagonal
for(i in 1:nrow(factor_df)) {
  var_name <- factor_df$Factor.variable[i]
  if(var_name %in% vars) {
    qv_matrix[var_name, var_name] <- factor_df$Factor.qv[i]
    interaction_matrix[var_name, var_name] <- "Main effect"
  }
}

# Melt data for plotting
interaction_melt <- melt(interaction_matrix, na.rm = FALSE)
qv_melt <- melt(qv_matrix, na.rm = FALSE)
colnames(interaction_melt) <- c("Var1", "Var2", "Interaction_Type")
colnames(qv_melt) <- c("Var1", "Var2", "Q_value")

# Combine both datasets
plot_data <- merge(interaction_melt, qv_melt, by = c("Var1", "Var2"))
plot_data$Interaction_Type <- as.character(plot_data$Interaction_Type)

# Create abbreviated type labels
plot_data$Type_Short <- gsub("Enhance, nonlinear", "E-NL", plot_data$Interaction_Type)
plot_data$Type_Short <- gsub("Enhance, bi-", "E-Bi", plot_data$Type_Short)
plot_data$Type_Short <- gsub("Weaken, uni-", "W-Uni", plot_data$Type_Short)
plot_data$Type_Short <- gsub("Weaken, nonlinear", "W-NL", plot_data$Type_Short)
plot_data$Type_Short <- gsub("Main effect", "Main", plot_data$Type_Short)

# Create combined label (type + Q-value)
plot_data$Label <- ifelse(!is.na(plot_data$Q_value),
                          paste0(plot_data$Type_Short, "\n", 
                                 sprintf("%.3f", plot_data$Q_value)),
                          "")

# Plot A: Heatmap with both type and Q-value
p2 <- ggplot(plot_data, aes(x = Var2, y = Var1, fill = Q_value)) +
  geom_tile(color = "white", linewidth = 1) +
  geom_text(aes(label = Label), size = 2.5, lineheight = 0.8) +
  scale_fill_gradient2(low = "#FFFFFF", mid = "#E69F00", high = "#D55E00",
                       midpoint = 0.25, na.value = "grey90",
                       limits = c(0, max(plot_data$Q_value, na.rm = TRUE))) +
  labs(title = "Interaction Detector: Types and Q-values",
       subtitle = "Diagonal = main effects | Off-diagonal = interactions\nE-NL: Enhance nonlinear, E-Bi: Enhance bi-, W-Uni: Weaken uni-, Main: Main effect",
       x = "", y = "",
       fill = "Q-statistic") +
  theme_minimal() +
  theme(plot.title = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(size = 9),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
        axis.text.y = element_text(size = 10),
        legend.position = "right",
        panel.grid = element_blank())

ggsave("GD_Results/Figures/Interaction_Heatmap_with_Values.pdf", 
       plot = p2, width = 14, height = 12, dpi = 300)
cat("✓ Saved: Interaction_Heatmap_with_Values.pdf\n")

# Plot B: Clean Q-values only (publication ready)
p2_clean <- ggplot(plot_data, aes(x = Var2, y = Var1, fill = Q_value)) +
  geom_tile(color = "white", linewidth = 1) +
  geom_text(aes(label = ifelse(!is.na(Q_value), 
                               sprintf("%.3f", Q_value), "")), 
            size = 3.5) +
  scale_fill_gradient2(low = "#FFFFFF", mid = "#FDB863", high = "#B2182B",
                       midpoint = 0.25, na.value = "grey90",
                       limits = c(0, max(plot_data$Q_value, na.rm = TRUE))) +
  labs(title = "Interaction Q-statistics",
       subtitle = "Diagonal: main effects | Off-diagonal: interaction effects",
       x = "", y = "",
       fill = "Q-statistic") +
  theme_minimal() +
  theme(plot.title = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(size = 10),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 11, face = "bold"),
        axis.text.y = element_text(size = 11, face = "bold"),
        legend.position = "right",
        legend.title = element_text(size = 11, face = "bold"),
        panel.grid = element_blank(),
        panel.background = element_rect(fill = "white"))

ggsave("GD_Results/Figures/Interaction_Qvalues_Clean.pdf", 
       plot = p2_clean, width = 12, height = 10, dpi = 300)
cat("✓ Saved: Interaction_Qvalues_Clean.pdf\n")

# Plot C: Interaction types only (color-coded)
p2_types <- ggplot(plot_data, aes(x = Var2, y = Var1, fill = Interaction_Type)) +
  geom_tile(color = "white", linewidth = 1) +
  geom_text(aes(label = Type_Short), size = 3) +
  scale_fill_manual(values = c("Enhance, nonlinear" = "#D55E00",
                               "Enhance, bi-" = "#E69F00",
                               "Weaken, uni-" = "#56B4E9",
                               "Weaken, nonlinear" = "#009E73",
                               "Main effect" = "#999999"),
                    na.value = "grey95") +
  labs(title = "Interaction Types",
       subtitle = "How variable pairs interact",
       x = "", y = "",
       fill = "Interaction Type") +
  theme_minimal() +
  theme(plot.title = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(size = 10),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
        axis.text.y = element_text(size = 10),
        legend.position = "bottom",
        legend.text = element_text(size = 9),
        panel.grid = element_blank())

ggsave("GD_Results/Figures/Interaction_Types_Only.pdf", 
       plot = p2_types, width = 12, height = 10, dpi = 300)
cat("✓ Saved: Interaction_Types_Only.pdf\n")

# 5.4 Risk Detector Plots (for each variable)
cat("\n[4/7] Creating Risk Detector plots...\n")

risk_plots <- list()
plot_count <- 0

for(i in seq_along(risk_vars)) {
  var_name <- risk_vars[i]
  
  tryCatch({
    risk_df <- as.data.frame(unclass(gd_results$Risk.mean[[var_name]]))
    
    # Check if data is valid
    if(nrow(risk_df) > 0 && ncol(risk_df) > 0) {
      # Extract mean values (usually first column)
      risk_df$mean_value <- as.numeric(risk_df[, 1])
      risk_df$Stratum <- rownames(risk_df)
      
      # Remove NA values
      risk_df <- risk_df[complete.cases(risk_df), ]
      
      if(nrow(risk_df) > 0) {
        # Reorder by mean value
        risk_df <- risk_df[order(risk_df$mean_value, decreasing = FALSE), ]
        risk_df$Stratum <- factor(risk_df$Stratum, levels = risk_df$Stratum)
        
        p <- ggplot(risk_df, aes(x = Stratum, y = mean_value)) +
          geom_point(size = 3, color = "#D55E00") +
          geom_segment(aes(xend = Stratum, y = 0, yend = mean_value), 
                       color = "#D55E00", linewidth = 1) +
          coord_flip() +
          labs(title = paste("Risk Detector:", var_name),
               x = "Strata",
               y = "Mean Shannon Diversity") +
          theme_minimal() +
          theme(plot.title = element_text(face = "bold", size = 12))
        
        plot_count <- plot_count + 1
        risk_plots[[plot_count]] <- p
        
        # Save individual plots
        ggsave(paste0("GD_Results/Figures/Risk_Detector_", var_name, ".pdf"), 
               plot = p, width = 8, height = 6, dpi = 300)
      }
    }
  }, error = function(e) {
    cat("Warning: Could not create plot for", var_name, "-", e$message, "\n")
  })
}

cat("✓ Created", plot_count, "individual Risk Detector plots\n")

# 5.5 Combine all risk plots into one figure
cat("\n[5/7] Combining all Risk Detector plots...\n")
if(length(risk_plots) > 0) {
  n_plots <- length(risk_plots)
  n_cols <- ceiling(sqrt(n_plots))
  n_rows <- ceiling(n_plots / n_cols)
  
  png("GD_Results/Figures/Risk_Detector_All_Variables.pdf", 
      width = n_cols * 800, height = n_rows * 600, res = 150)
  do.call(grid.arrange, c(risk_plots, ncol = n_cols))
  dev.off()
  
  cat("✓ Saved: Risk_Detector_All_Variables.pdf\n")
} else {
  cat("Warning: No Risk Detector plots were created\n")
}

# 5.6 Create Summary Comparison Plot
cat("\n[6/7] Creating summary comparison plot...\n")

# Prepare data for comparison
factor_summary <- factor_df_plot[order(factor_df_plot$q_statistic, decreasing = TRUE), ]
factor_summary$Type <- "Main Effect"
factor_summary$Comparison <- factor_summary$Variable

# Get top interactions
top_interactions <- summary_table[1:min(10, nrow(summary_table)), ]
interaction_summary <- data.frame(
  Variable = paste(top_interactions$`Variable 1`, "×", top_interactions$`Variable 2`),
  q_statistic = top_interactions$`Q-value (interaction)`,
  p_value = NA,
  Significance = "***",
  Type = "Interaction",
  Comparison = paste(top_interactions$`Variable 1`, "×", top_interactions$`Variable 2`),
  stringsAsFactors = FALSE
)

# Combine for comparison plot
comparison_data <- rbind(
  factor_summary[, c("Comparison", "q_statistic", "Type")],
  interaction_summary[, c("Comparison", "q_statistic", "Type")]
)
comparison_data <- comparison_data[order(comparison_data$q_statistic, decreasing = FALSE), ]
comparison_data$Comparison <- factor(comparison_data$Comparison, levels = comparison_data$Comparison)

p_comparison <- ggplot(comparison_data, aes(x = Comparison, y = q_statistic, fill = Type)) +
  geom_bar(stat = "identity") +
  geom_text(aes(label = sprintf("%.3f", q_statistic)), 
            hjust = -0.1, size = 2.5) +
  scale_fill_manual(values = c("Main Effect" = "#56B4E9", "Interaction" = "#D55E00")) +
  coord_flip() +
  labs(title = "Comparison: Main Effects vs. Top Interactions",
       subtitle = "Q-statistics showing explanatory power",
       x = "",
       y = "Q-statistic",
       fill = "Effect Type") +
  ylim(0, max(comparison_data$q_statistic) * 1.15) +
  theme_minimal() +
  theme(plot.title = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(size = 11),
        axis.title = element_text(face = "bold"),
        legend.position = "bottom")

ggsave("GD_Results/Figures/Comparison_Main_vs_Interactions.pdf", 
       plot = p_comparison, width = 12, height = 10, dpi = 300)
cat("✓ Saved: Comparison_Main_vs_Interactions.pdf\n")

# 5.7 Create Summary Dashboard
cat("\n[7/7] Creating summary dashboard...\n")

# Create text summary
summary_text <- paste0(
  "GD Analysis Summary\n\n",
  "Total Variables: ", nrow(factor_df), "\n",
  "Significant Variables (p<0.05): ", sum(factor_df_plot$Significance != "ns"), "\n",
  "Highest Q-statistic: ", sprintf("%.4f", max(factor_df_plot$q_statistic)), 
  " (", factor_df_plot$Variable[which.max(factor_df_plot$q_statistic)], ")\n",
  "Total Interactions: ", nrow(interaction_df), "\n",
  "Strongest Interaction: ", sprintf("%.4f", max(summary_table$`Q-value (interaction)`)), "\n",
  "Analysis Date: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")
)

# Create a simple text plot
p_summary <- ggplot() + 
  annotate("text", x = 0.5, y = 0.5, 
           label = summary_text, 
           size = 5, hjust = 0, vjust = 1,
           family = "mono") +
  theme_void() +
  labs(title = "Geographical Detector Analysis Summary") +
  theme(plot.title = element_text(face = "bold", size = 16, hjust = 0.5))

ggsave("GD_Results/Figures/Analysis_Summary.pdf", 
       plot = p_summary, width = 10, height = 6, dpi = 300)
cat("✓ Saved: Analysis_Summary.pdf\n")

# 6. Generate Summary Report ---------------------------------------------------

cat("\n==============================================================================\n")
cat("=== GEOGRAPHICAL DETECTOR ANALYSIS COMPLETE ===\n")
cat("==============================================================================\n")

cat("\n--- FILE OUTPUTS ---\n")
cat("\nCSV Files (in GD_Results/):\n")
cat("  • Factor_Detector.csv\n")
cat("  • Interaction_Detector.csv\n")
cat("  • Interaction_Summary_Table.csv\n")
cat("  • Risk_Mean_[variable].csv (", length(risk_vars), "files)\n", sep = "")
if(!is.null(gd_results$Ecological.detector)) {
  cat("  • Ecological_Detector.csv\n")
}

cat("\nFigures (in GD_Results/Figures/):\n")
cat("  1. GD_All_Plots.pdf - Default GD package plots\n")
cat("  2. Factor_Detector_Barplot.pdf - Q-statistics by variable\n")
cat("  3. Interaction_Heatmap_with_Values.pdf - Types + Q-values\n")
cat("  4. Interaction_Qvalues_Clean.pdf - Clean Q-values only\n")
cat("  5. Interaction_Types_Only.pdf - Interaction types color-coded\n")
cat("  6. Risk_Detector_[variable].pdf (", plot_count, " files)\n", sep = "")
cat("  7. Risk_Detector_All_Variables.pdf - Combined risk plots\n")
cat("  8. Comparison_Main_vs_Interactions.pdf - Main vs interaction effects\n")
cat("  9. Analysis_Summary.pdf - Text summary\n")

cat("\n--- ANALYSIS RESULTS ---\n")
cat("\nTop 5 Factors by Q-statistic:\n")
top_factors <- factor_df_plot[order(factor_df_plot$q_statistic, decreasing = TRUE), ][1:min(5, nrow(factor_df_plot)), ]
for(i in 1:nrow(top_factors)) {
  cat(sprintf("  %d. %s: Q=%.4f, p=%.4f %s\n", 
              i, 
              top_factors$Variable[i], 
              top_factors$q_statistic[i], 
              top_factors$p_value[i],
              top_factors$Significance[i]))
}

cat("\nTop 5 Interactions by Q-statistic:\n")
top_int <- summary_table[1:min(5, nrow(summary_table)), ]
for(i in 1:nrow(top_int)) {
  cat(sprintf("  %d. %s × %s: Q=%.4f (Gain=%.4f) [%s]\n",
              i,
              top_int$`Variable 1`[i],
              top_int$`Variable 2`[i],
              top_int$`Q-value (interaction)`[i],
              top_int$`Interaction Gain`[i],
              top_int$`Interaction Type`[i]))
}

cat("\n--- SUMMARY STATISTICS ---\n")
cat("Total Variables Analyzed:", nrow(factor_df), "\n")
cat("Significant Variables (p < 0.05):", sum(factor_df_plot$Significance != "ns"), "\n")
cat("Non-significant Variables:", sum(factor_df_plot$Significance == "ns"), "\n")
cat("Mean Q-statistic:", sprintf("%.4f", mean(factor_df_plot$q_statistic)), "\n")
cat("SD Q-statistic:", sprintf("%.4f", sd(factor_df_plot$q_statistic)), "\n")
cat("Total Interactions:", nrow(interaction_df), "\n")
cat("Enhance, nonlinear:", sum(grepl("Enhance, nonlinear", interaction_df$Interaction.interaction)), "\n")
cat("Enhance, bi-:", sum(grepl("Enhance, bi-", interaction_df$Interaction.interaction)), "\n")
cat("Weaken, uni-:", sum(grepl("Weaken, uni-", interaction_df$Interaction.interaction)), "\n")

cat("\n==============================================================================\n")
cat("Analysis completed successfully at", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("All results saved to: GD_Results/\n")
cat("==============================================================================\n")

# Optional: Open the results folder
# shell.exec("GD_Results")  # Windows
# system("open GD_Results")  # Mac
# system("xdg-open GD_Results")  # Linux

# ==============================================================================
# Enhanced Interaction Detector Visualization
# Shows both interaction types AND Q-values on the heatmap
# ==============================================================================

library(GD)
library(ggplot2)
library(reshape2)

# Set working directory
setwd("D:/paper/PHD/20250114szuplantmicrobia/1.4GD")

# Load data and run GD model
gd_data <- read.csv("gd.csv", row.names = 1)
gd_formula <- Shannon1 ~ Building_h + DEM + Greenness + landsource + 
  landuse_ad + linedensit + population + Slope + transport

gd_results <- gdm(gd_formula, data = gd_data)
factor_df <- as.data.frame(unclass(gd_results$Factor.detector))
interaction_df <- as.data.frame(unclass(gd_results$Interaction.detector))

# Create output directories
if(!dir.exists("GD_Results/Figures")) dir.create("GD_Results/Figures", recursive = TRUE)

# ==============================================================================
# METHOD 1: Interaction Type + Q-values in cells
# ==============================================================================

cat("Creating Interaction Detector heatmap with Q-values...\n")

# Extract unique variables
vars <- unique(c(interaction_df$Interaction.var1, interaction_df$Interaction.var2))
n_vars <- length(vars)

# Create matrices for interaction types and Q-values
interaction_matrix <- matrix(NA, nrow = n_vars, ncol = n_vars,
                             dimnames = list(vars, vars))
qv_matrix <- matrix(NA, nrow = n_vars, ncol = n_vars,
                    dimnames = list(vars, vars))

# Fill matrices
for(i in 1:nrow(interaction_df)) {
  var1 <- interaction_df$Interaction.var1[i]
  var2 <- interaction_df$Interaction.var2[i]
  interaction_type <- interaction_df$Interaction.interaction[i]
  qv12 <- interaction_df$Interaction.qv12[i]
  
  interaction_matrix[var1, var2] <- interaction_type
  interaction_matrix[var2, var1] <- interaction_type
  
  qv_matrix[var1, var2] <- qv12
  qv_matrix[var2, var1] <- qv12
}

# Add main effects on diagonal
for(i in 1:nrow(factor_df)) {
  var_name <- factor_df$Factor.variable[i]
  if(var_name %in% vars) {
    qv_matrix[var_name, var_name] <- factor_df$Factor.qv[i]
    interaction_matrix[var_name, var_name] <- "Main effect"
  }
}

# Melt data
interaction_melt <- melt(interaction_matrix, na.rm = FALSE)
qv_melt <- melt(qv_matrix, na.rm = FALSE)
colnames(interaction_melt) <- c("Var1", "Var2", "Interaction_Type")
colnames(qv_melt) <- c("Var1", "Var2", "Q_value")

# Combine
plot_data <- merge(interaction_melt, qv_melt, by = c("Var1", "Var2"))
plot_data$Interaction_Type <- as.character(plot_data$Interaction_Type)

# Create abbreviated labels for interaction types
plot_data$Type_Short <- gsub("Enhance, nonlinear", "E-NL", plot_data$Interaction_Type)
plot_data$Type_Short <- gsub("Enhance, bi-", "E-Bi", plot_data$Type_Short)
plot_data$Type_Short <- gsub("Weaken, uni-", "W-Uni", plot_data$Type_Short)
plot_data$Type_Short <- gsub("Weaken, nonlinear", "W-NL", plot_data$Type_Short)
plot_data$Type_Short <- gsub("Main effect", "Main", plot_data$Type_Short)

# Create label combining type and Q-value
plot_data$Label <- ifelse(!is.na(plot_data$Q_value),
                          paste0(plot_data$Type_Short, "\n", 
                                 sprintf("%.3f", plot_data$Q_value)),
                          "")

# Plot 1: Heatmap with Type + Q-value in cells
p1 <- ggplot(plot_data, aes(x = Var2, y = Var1, fill = Q_value)) +
  geom_tile(color = "white", linewidth = 1) +
  geom_text(aes(label = Label), size = 2.5, lineheight = 0.8) +
  scale_fill_gradient2(low = "#FFFFFF", mid = "#E69F00", high = "#D55E00",
                       midpoint = 0.25, na.value = "grey90",
                       limits = c(0, max(plot_data$Q_value, na.rm = TRUE))) +
  labs(title = "Interaction Detector: Types and Q-values",
       subtitle = "Diagonal = main effects | Off-diagonal = interaction effects\nE-NL: Enhance nonlinear, E-Bi: Enhance bi-, W-Uni: Weaken uni-",
       x = "", y = "",
       fill = "Q-statistic") +
  theme_minimal() +
  theme(plot.title = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(size = 9),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
        axis.text.y = element_text(size = 10),
        legend.position = "right",
        panel.grid = element_blank())

ggsave("GD_Results/Figures/Interaction_Heatmap_with_Values.pdf", 
       plot = p1, width = 14, height = 12, dpi = 300)
print(p1)

# ==============================================================================
# METHOD 2: Two separate heatmaps side by side
# ==============================================================================

# Heatmap A: Interaction Types
p2a <- ggplot(plot_data, aes(x = Var2, y = Var1, fill = Interaction_Type)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = Type_Short), size = 3) +
  scale_fill_manual(values = c("Enhance, nonlinear" = "#D55E00",
                               "Enhance, bi-" = "#E69F00",
                               "Weaken, uni-" = "#56B4E9",
                               "Weaken, nonlinear" = "#009E73",
                               "Main effect" = "#999999"),
                    na.value = "grey95") +
  labs(title = "A) Interaction Types",
       x = "", y = "",
       fill = "Interaction") +
  theme_minimal() +
  theme(plot.title = element_text(face = "bold", size = 12),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
        axis.text.y = element_text(size = 9),
        legend.position = "bottom",
        legend.text = element_text(size = 8),
        panel.grid = element_blank())

# Heatmap B: Q-values with numbers
p2b <- ggplot(plot_data, aes(x = Var2, y = Var1, fill = Q_value)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.3f", Q_value)), size = 2.8) +
  scale_fill_gradient2(low = "#FFFFFF", mid = "#E69F00", high = "#D55E00",
                       midpoint = 0.25, na.value = "grey90",
                       limits = c(0, max(plot_data$Q_value, na.rm = TRUE))) +
  labs(title = "B) Q-statistics",
       x = "", y = "",
       fill = "Q-value") +
  theme_minimal() +
  theme(plot.title = element_text(face = "bold", size = 12),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
        axis.text.y = element_text(size = 9),
        legend.position = "bottom",
        panel.grid = element_blank())

# Combine both heatmaps
library(gridExtra)
p2_combined <- grid.arrange(p2a, p2b, ncol = 2)

ggsave("GD_Results/Figures/Interaction_Dual_Heatmap.pdf", 
       plot = p2_combined, width = 18, height = 10, dpi = 300)

# ==============================================================================
# METHOD 3: Q-values only (clean version for publications)
# ==============================================================================

p3 <- ggplot(plot_data, aes(x = Var2, y = Var1, fill = Q_value)) +
  geom_tile(color = "white", linewidth = 1) +
  geom_text(aes(label = ifelse(!is.na(Q_value), 
                               sprintf("%.3f", Q_value), "")), 
            size = 3.5) +
  scale_fill_gradient2(low = "#FFFFFF", mid = "#FDB863", high = "#B2182B",
                       midpoint = 0.25, na.value = "grey90",
                       limits = c(0, max(plot_data$Q_value, na.rm = TRUE))) +
  labs(title = "Interaction Q-statistics",
       subtitle = "Diagonal shows main effects | Off-diagonal shows interaction effects",
       x = "", y = "",
       fill = "Q-statistic") +
  theme_minimal() +
  theme(plot.title = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(size = 10),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 11, face = "bold"),
        axis.text.y = element_text(size = 11, face = "bold"),
        legend.position = "right",
        legend.title = element_text(size = 11, face = "bold"),
        panel.grid = element_blank(),
        panel.background = element_rect(fill = "white"),
        plot.background = element_rect(fill = "white"))

ggsave("GD_Results/Figures/Interaction_Qvalues_Clean.pdf", 
       plot = p3, width = 12, height = 10, dpi = 300)
print(p3)

# ==============================================================================
# METHOD 4: Colored by type, sized by Q-value (advanced)
# ==============================================================================

p4 <- ggplot(plot_data, aes(x = Var2, y = Var1)) +
  geom_tile(aes(fill = Interaction_Type), color = "white", linewidth = 1) +
  geom_point(aes(size = Q_value), shape = 21, fill = "white", alpha = 0.7) +
  geom_text(aes(label = sprintf("%.2f", Q_value)), size = 2.5, fontface = "bold") +
  scale_fill_manual(values = c("Enhance, nonlinear" = "#D55E00",
                               "Enhance, bi-" = "#E69F00",
                               "Weaken, uni-" = "#56B4E9",
                               "Weaken, nonlinear" = "#009E73",
                               "Main effect" = "#999999"),
                    na.value = "grey95") +
  scale_size_continuous(range = c(3, 15)) +
  labs(title = "Interaction Types with Q-value Magnitudes",
       subtitle = "Color = interaction type | Circle size = Q-value magnitude",
       x = "", y = "",
       fill = "Interaction Type",
       size = "Q-statistic") +
  theme_minimal() +
  theme(plot.title = element_text(face = "bold", size = 13),
        plot.subtitle = element_text(size = 10),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
        axis.text.y = element_text(size = 10),
        legend.position = "bottom",
        legend.box = "vertical",
        panel.grid = element_blank())

ggsave("GD_Results/Figures/Interaction_Type_Size.pdf", 
       plot = p4, width = 14, height = 12, dpi = 300)
print(p4)

# ==============================================================================
# Summary Table Export
# ==============================================================================

cat("\nCreating summary table...\n")

# Create interaction summary table
summary_table <- interaction_df[, c("Interaction.var1", "Interaction.var2", 
                                    "Interaction.qv12", "Interaction.interaction")]
colnames(summary_table) <- c("Variable 1", "Variable 2", "Q-value (interaction)", "Interaction Type")

# Add comparison with individual Q-values
summary_table$`Q-value (var1)` <- interaction_df$Interaction.qv1
summary_table$`Q-value (var2)` <- interaction_df$Interaction.qv2

# Calculate interaction gain
summary_table$`Interaction Gain` <- summary_table$`Q-value (interaction)` - 
  pmax(summary_table$`Q-value (var1)`, summary_table$`Q-value (var2)`)

# Reorder columns
summary_table <- summary_table[, c("Variable 1", "Variable 2", 
                                   "Q-value (var1)", "Q-value (var2)", 
                                   "Q-value (interaction)", "Interaction Gain",
                                   "Interaction Type")]

# Sort by interaction Q-value
summary_table <- summary_table[order(summary_table$`Q-value (interaction)`, decreasing = TRUE), ]

# Export
write.csv(summary_table, "GD_Results/Interaction_Summary_Table.csv", row.names = FALSE)

# Print top 10 interactions
cat("\nTop 10 Variable Interactions:\n")
print(head(summary_table, 10))

cat("\n==============================================================================\n")
cat("Interaction visualizations created successfully!\n")
cat("Files saved:\n")
cat("  1. Interaction_Heatmap_with_Values.pdf - Type + Q-values in cells\n")
cat("  2. Interaction_Dual_Heatmap.pdf - Side-by-side comparison\n")
cat("  3. Interaction_Qvalues_Clean.pdf - Clean Q-values only (publication ready)\n")
cat("  4. Interaction_Type_Size.pdf - Advanced visualization with circle sizes\n")
cat("  5. Interaction_Summary_Table.csv - Detailed numerical summary\n")
cat("==============================================================================\n")

#### betaNTI ####
library(tidyverse)
library(magrittr)
library(ggplot2)
library(microeco)#citation("microeco") ?microeco ?microtable
library(pheatmap)
# ASV路径位置####
setwd("D:/paper/PHD/20250114szuplantmicrobia/1.5ASV")
getwd()
# 载入数据####
otu <- read.csv("otu.csv", row.names = 1)       # 所有OTU表格
group <- read.csv("group.csv", row.names = 1)   # 样本信息表
tax <- read.csv("tax.csv", row.names = 1)       # 分类注释表
phylo_tree_16S <- ape::read.tree("tree.nwk")    # 读取进化树
# 检查树是否读取成功
# print group
print(head(otu))
print(head(tax))
print(head(group))
print(phylo_tree_16S)

mt <- microtable$new(
  otu_table = otu,             #ASV
  tax_table = tax,             #tax
  sample_table = group,        #group
  phylo_tree = phylo_tree_16S  #tree
)
mt
mt$tidy_dataset()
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
t1 <- trans_abund$new(dataset = mt, taxrank = "Domain", ntaxa = 8, groupmean = "Plant")
# Require ggalluvial package
library(ggalluvial)
# Plot with x-axis (Plant) ordered from smallest to largest
t1 <- trans_abund$new(dataset = mt, taxrank = "Domain", ntaxa = 15, groupmean = "Plant")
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
unique(mt$sample_table$Plant)
t1 <- trans_abund$new(dataset = mt, taxrank = "Phylum", ntaxa = 15, groupmean = "Plant")
g1 <- t1$plot_bar(others_color = "grey70", legend_text_italic = FALSE, coord_flip = F,clustering = F)+ 
  theme_classic() + 
  theme(axis.title.y = element_text(size = 18),
        axis.text.x = element_text(angle = 30, hjust = 1, size = 11))
g1
ggsave("0.0 abundance_Phylum_15.pdf", g1, width = 16, height = 10)
ggsave("0.0 abundance_Phylum_15.png", g1, width = 16, height = 10) 
t1 <- trans_abund$new(dataset = mt, taxrank = "Phylum", ntaxa = 15)
# require package ggh4x, first run install.packages("ggh4x") if not installed
g1 <- t1$plot_bar(others_color = "grey70", facet ="Plant", xtext_keep = FALSE, legend_text_italic = FALSE, barwidth = 1)+ 
  theme_classic() + 
  theme(axis.title.y = element_text(size = 18),
        axis.text.x = element_text(angle = 30, hjust = 1, size = 5))
g1
ggsave("0.0 abundance_Phylum_Type.pdf", g1, width = 16, height = 10)
ggsave("0.0 abundance_Phylum_Type.png", g1, width = 16, height = 10) 
t1 <- trans_abund$new(dataset = mt, taxrank = "Domain", ntaxa = 15)
# require package ggh4x, first run install.packages("ggh4x") if not installed
g1 <- t1$plot_bar(others_color = "grey70", facet = "Plant", xtext_keep = FALSE, legend_text_italic = FALSE, barwidth = 1)+ 
  theme_classic() + 
  theme(axis.title.y = element_text(size = 18),
        axis.text.x = element_text(angle = 30, hjust = 1, size = 5))
g1
ggsave("0.0f abundance_Domain_Type.pdf", g1, width = 16, height = 10)
ggsave("0.0f abundance_Domain_Type.png", g1, width = 16, height = 10) 
#需要导入树结构####
library(ggplot2)
library(microeco)
library(magrittr)

# ---- 封装一个函数，避免重复代码 ----
calc_betaNRI <- function(dataset, group_col) {
  
  sesbeta_each <- list()
  all_groups   <- unique(dataset$sample_table[, group_col])
  
  for (i in all_groups) {
    test <- trans_nullmodel$new(
      dataset,
      group        = group_col,
      select_group = i,
      filter_thres = 0.0005
    )
    test$cal_ses_betampd(runs = 500, abundance.weighted = TRUE)
    sesbeta_each[[i]] <- test$res_ses_betampd
  }
  
  # 合并为对称矩阵
  beta_mat <- lapply(sesbeta_each, reshape2::melt) %>%
    do.call(rbind, .) %>%
    reshape2::dcast(Var1 ~ Var2, value.var = "value")
  
  rownames(beta_mat) <- beta_mat[, 1]
  beta_mat <- beta_mat[, -1, drop = FALSE]
  
  return(beta_mat)
}

# ==============================
# 按 Plant 分组（Tree / Shrub / Grass）
# ==============================
mt$beta_diversity[["betaNRI_Plant"]] <- calc_betaNRI(mt, "Plant")

t_plant <- trans_beta$new(dataset = mt, group = "Plant", measure = "betaNRI_Plant")
t_plant$cal_group_distance()
t_plant$cal_group_distance_diff(method = "wilcox")

g_plant <- t_plant$plot_group_distance(boxplot_add = "mean") +
  geom_hline(yintercept = -2, linetype = 2, color = "steelblue") +
  geom_hline(yintercept =  2, linetype = 2, color = "firebrick") +
  labs(title = "betaNRI by Plant type", y = "betaNRI")

# ==============================
# 按 Risk1 分组（Low.risk / High.risk）
# ==============================
mt$beta_diversity[["betaNRI_Risk"]] <- calc_betaNRI(mt, "Risk1")

t_risk <- trans_beta$new(dataset = mt, group = "Risk1", measure = "betaNRI_Risk")
t_risk$cal_group_distance()
t_risk$cal_group_distance_diff(method = "wilcox")

g_risk <- t_risk$plot_group_distance(boxplot_add = "mean") +
  geom_hline(yintercept = -2, linetype = 2, color = "steelblue") +
  geom_hline(yintercept =  2, linetype = 2, color = "firebrick") +
  labs(title = "betaNRI by Risk level", y = "betaNRI")

# ==============================
# 拼图展示
# ==============================
library(cowplot)
plot_grid(g_plant, g_risk, ncol = 2, labels = c("A", "B"))
#tmap####

###############------Personality experiment------##########
#2.ternary plot 补充绘图####
library(microeco)
library(ggtern)
library(ggplot2)
#Bacteria
t1 <- trans_abund$new(dataset = Bacteria, taxrank = "Phylum", ntaxa = 10, groupmean = "Plant")
g7 <-t1$plot_tern()+ 
  tern_limits(T = 0.5, L = 0.5, R = 0.5) +  # 将三个顶点的上限设为 0.7，从而放大中心区域
  theme_bw() +                              # 使用简洁主题
  theme_showarrows()                        # 显示坐标轴箭头，方便阅读比例
#解决颜色不足的警告（可选，如果物种多建议加上）
g7 <- g7 + scale_colour_brewer(palette = "Paired") + scale_fill_brewer(palette = "Paired")
g7

t1 <- trans_abund$new(dataset = Bacteria, taxrank = "Phylum", ntaxa = 10, groupmean = "Risk1")
g7 <-t1$plot_tern()+ 
  tern_limits(T = 0.5, L = 0.5, R = 0.5) +  # 将三个顶点的上限设为 0.7，从而放大中心区域
  theme_bw() +                              # 使用简洁主题
  theme_showarrows()                        # 显示坐标轴箭头，方便阅读比例
#解决颜色不足的警告（可选，如果物种多建议加上）
g7 <- g7 + scale_colour_brewer(palette = "Paired") + scale_fill_brewer(palette = "Paired")
g7

t1 <- trans_abund$new(dataset = Bacteria, taxrank = "Order", ntaxa = 10, groupmean = "Plant")
g7 <-t1$plot_tern()+ 
  tern_limits(T = 0.5, L = 0.5, R = 0.5) +  # 将三个顶点的上限设为 0.7，从而放大中心区域
  theme_bw() +                              # 使用简洁主题
  theme_showarrows()                        # 显示坐标轴箭头，方便阅读比例
#解决颜色不足的警告（可选，如果物种多建议加上）
g7 <- g7 + scale_colour_brewer(palette = "Paired") + scale_fill_brewer(palette = "Paired")
g7

t1 <- trans_abund$new(dataset = Bacteria, taxrank = "Order", ntaxa = 10, groupmean = "Risk1")
g7 <-t1$plot_tern()+ 
  tern_limits(T = 0.5, L = 0.5, R = 0.5) +  # 将三个顶点的上限设为 0.7，从而放大中心区域
  theme_bw() +                              # 使用简洁主题
  theme_showarrows()                        # 显示坐标轴箭头，方便阅读比例
#解决颜色不足的警告（可选，如果物种多建议加上）
g7 <- g7 + scale_colour_brewer(palette = "Paired") + scale_fill_brewer(palette = "Paired")
g7

#Archaea
t1 <- trans_abund$new(dataset = Archaea, taxrank = "Phylum", ntaxa = 10, groupmean = "Plant")
g7 <-t1$plot_tern()
g7 <- g7 + scale_colour_brewer(palette = "Paired") + scale_fill_brewer(palette = "Paired")
g7
t1 <- trans_abund$new(dataset = Archaea, taxrank = "Phylum", ntaxa = 10, groupmean = "Risk1")
g7 <-t1$plot_tern()
g7 <- g7 + scale_colour_brewer(palette = "Paired") + scale_fill_brewer(palette = "Paired")
g7
t1 <- trans_abund$new(dataset = Archaea, taxrank = "Order", ntaxa = 10, groupmean = "Plant")
g7 <-t1$plot_tern()
g7 <- g7 + scale_colour_brewer(palette = "Paired") + scale_fill_brewer(palette = "Paired")
g7
t1 <- trans_abund$new(dataset = Archaea, taxrank = "Order", ntaxa = 10, groupmean = "Risk1")
g7 <- g7 + scale_colour_brewer(palette = "Paired") + scale_fill_brewer(palette = "Paired")
g7
#Figure3####
#整理合并后保存
library(microeco)
library(ggtern)
library(ggplot2)

# ── 参数配置表（数据集 / 分类阶元 / 分组变量 / 是否限制轴范围） ────────────
plot_configs <- list(
  list(dataset = "Bacteria", taxrank = "Phylum", groupmean = "Plant",  limit = TRUE),
  list(dataset = "Bacteria", taxrank = "Phylum", groupmean = "Risk1",  limit = TRUE),
  list(dataset = "Bacteria", taxrank = "Order",  groupmean = "Plant",  limit = TRUE),
  list(dataset = "Bacteria", taxrank = "Order",  groupmean = "Risk1",  limit = TRUE),
  list(dataset = "Archaea",  taxrank = "Phylum", groupmean = "Plant",  limit = FALSE),
  list(dataset = "Archaea",  taxrank = "Phylum", groupmean = "Risk1",  limit = FALSE),
  list(dataset = "Archaea",  taxrank = "Order",  groupmean = "Plant",  limit = FALSE),
  list(dataset = "Archaea",  taxrank = "Order",  groupmean = "Risk1",  limit = FALSE)
)

# ── 绘图函数 ───────────────────────────────────────────────────────────────
make_tern_plot <- function(cfg) {
  ds   <- get(cfg$dataset)   # 根据字符串名称获取数据集对象
  t1   <- trans_abund$new(dataset = ds, taxrank = cfg$taxrank,
                          ntaxa = 10, groupmean = cfg$groupmean)
  g <- t1$plot_tern() +
    scale_colour_brewer(palette = "Paired") +
    scale_fill_brewer(palette = "Paired") +
    ggtitle(paste(cfg$dataset, cfg$taxrank, cfg$groupmean, sep = " - "))
  
  if (cfg$limit) {
    g <- g +
      tern_limits(T = 0.5, L = 0.5, R = 0.5) +
      theme_bw() +
      theme_showarrows()
  }
  g
}

# ── 批量生成并保存为 PDF ───────────────────────────────────────────────────
pdf("tern_plots.pdf", width = 8, height = 7)
invisible(lapply(plot_configs, function(cfg) print(make_tern_plot(cfg))))
dev.off()

message("✅ 已保存：tern_plots.pdf（共 ", length(plot_configs), " 页）")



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