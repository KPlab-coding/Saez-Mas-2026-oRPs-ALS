# Data loading

#R Packages
library(readxl)
library(dplyr)
library(ggplot2)
library(patchwork)
library(fgsea)
library(stringr)

proteomics_dir = "path_to_input"

#Read the datasets
read_all_sheets = function(file_path) {
  sheets = excel_sheets(file_path)
  data_list = lapply(sheets, function(sheet) read_excel(file_path, sheet = sheet))
  names(data_list) = sheets
  return(data_list)
}

#hnRNPA2 Data
file_hnRNPA2 = paste0(proteomics_dir, "Pathways_hnRNPA2_Proteo.xlsx")
Pathways_hnRNPA2_Proteo = read_all_sheets(file_hnRNPA2)

#PR97 Data
file_PR97 = paste0(proteomics_dir, "Pathways_PR97_Proteo.xlsx")
Pathways_PR97_Proteo = read_all_sheets(file_PR97)

#TDP43 Data
file_TDP43 = paste0(proteomics_dir, "Pathways_TDP43_Proteo.xlsx")
Pathways_TDP43_Proteo = read_all_sheets(file_TDP43)


# Pathway plots

###### hnRNPA2 ######
top_pos_hnRNPA2 = Pathways_hnRNPA2_Proteo$JENSEN_list %>%
  arrange(desc(NES)) %>% 
  slice_head(n = 5) %>%
  mutate(pathway = factor(pathway, levels = rev(unique(pathway))))

top_pos_hnRNPA2$dummy = "NES_color"

n_x_hn = length(unique(top_pos_hnRNPA2$dummy))
n_y_hn = length(unique(top_pos_hnRNPA2$pathway))

p_hnRNPA2 = ggplot(top_pos_hnRNPA2,
                   aes(x = dummy, y = pathway, fill = NES)) +
  geom_tile(color = "black", width = 0.9, height = 0.9) +
  scale_fill_gradient(low = "white", high = "red3",
                      name = "NES",
                      limits = c(1, 2),
                      breaks = c(1, 1.5, 2),
                      guide = guide_colorbar(
                        title.position = "top",
                        title.hjust = 0.5
                      )) +
  labs(title = "hnRNPA2", x = "", y = "") +
  theme_minimal(base_size = 14) +
  theme(
    aspect.ratio = n_y_hn / n_x_hn, 
    panel.grid = element_blank(),
    axis.text.y = element_text(face = "bold", size = 10, color = "black"),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.position = "top",
    legend.direction = "horizontal",
    legend.key.width = unit(0.5, "cm"),
    legend.title = element_text(size = 12)
  )


###### TDP43 ######
top_pos_TDP43 = Pathways_TDP43_Proteo$JENSEN_list %>%
  arrange(desc(NES)) %>% 
  slice_head(n = 5) %>%
  mutate(pathway = factor(pathway, levels = rev(unique(pathway))))

top_pos_TDP43$dummy = "NES_color"

n_x_tdp = length(unique(top_pos_TDP43$dummy))
n_y_tdp = length(unique(top_pos_TDP43$pathway))

p_TDP43 = ggplot(top_pos_TDP43,
                 aes(x = dummy, y = pathway, fill = NES)) +
  geom_tile(color = "black", width = 0.9, height = 0.9) +
  scale_fill_gradient(low = "white", high = "red3",
                      name = "NES",
                      limits = c(1.2, 1.5),
                      breaks = c(1.2, 1.35, 1.5),
                      guide = guide_colorbar(
                        title.position = "top",
                        title.hjust = 0.5
                      )) +
  labs(title = "TDP43", x = "", y = "") +
  theme_minimal(base_size = 14) +
  theme(
    aspect.ratio = n_y_tdp / n_x_tdp,
    panel.grid = element_blank(),
    axis.text.y = element_text(face = "bold", size = 10, color = "black"),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.position = "top",
    legend.direction = "horizontal",
    legend.key.width = unit(0.5, "cm"),
    legend.title = element_text(size = 12)
  )


###### PR97 ######
top_pos_PR97 = Pathways_PR97_Proteo$JENSEN_list %>%
  arrange(desc(NES)) %>% 
  slice_head(n = 5) %>%
  mutate(pathway = factor(pathway, levels = rev(unique(pathway))))

top_pos_PR97$dummy = "NES_color"

n_x_pr = length(unique(top_pos_PR97$dummy))
n_y_pr = length(unique(top_pos_PR97$pathway))

p_PR97 = ggplot(top_pos_PR97,
                aes(x = dummy, y = pathway, fill = NES)) +
  geom_tile(color = "black", width = 0.9, height = 0.9) +
  scale_fill_gradient(low = "white", high = "red3",
                      name = "NES",
                      limits = c(2, 3),
                      breaks = c(2, 2.5, 3),
                      guide = guide_colorbar(
                        title.position = "top",
                        title.hjust = 0.5
                      )) +
  labs(title = "PR97", x = "", y = "") +
  theme_minimal(base_size = 14) +
  theme(
    aspect.ratio = n_y_pr / n_x_pr,
    panel.grid = element_blank(),
    axis.text.y = element_text(face = "bold", size = 10, color = "black"),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.position = "top",
    legend.direction = "horizontal",
    legend.key.width = unit(0.5, "cm"),
    legend.title = element_text(size = 12)
  )


#Plots
p_TDP43 
p_PR97
p_hnRNPA2
