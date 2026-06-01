# Data loading

#R Packages
library(readxl)
library(tidyverse) 

dir = "path_to_input"

#Read multi-sheet excel file into a list
excel_path = paste0(dir, "Pathways_BMAA_24h.xlsx")

Pathways_BMAA_24h = excel_path %>%
  excel_sheets() %>% 
  purrr::set_names() %>% 
  map(~ read_excel(path = excel_path, sheet = .x))

GO_BP = Pathways_BMAA_24h$C5_BP



# Pathway plot
#Extracting top 10 pathways
top10_bp = GO_BP %>% 
  as_tibble() %>% 
  filter(NES > 0) %>% 
  arrange(desc(NES)) %>% 
  head(10) %>% 
  mutate(
    pathway = gsub("GOBP_", "", pathway),
    pathway = gsub("_", " ", pathway),
    pathway = stringr::str_to_sentence(pathway)
  )

#Plot
pathway_theme = theme_minimal(base_size = 16) + 
  theme(
    plot.title = element_text(size = 18, face = "bold", margin = ggplot2::margin(b = 20)),
    axis.title = element_text(size = 12, face = "bold", color = "black"),
    axis.text = element_text(size = 12, color = "black"),
    axis.text.y = element_text(size = 14, face = "bold", color = "black"),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    axis.line.x = element_line(color = "grey")
  )

plot_bp = ggplot(top10_bp, aes(x = NES, y = reorder(pathway, NES))) +
  geom_bar(stat = "identity", fill = "#9ECAE1", color = "black", width = 0.75) +
  labs(title = "GO: BP", subtitle = "BMAA vs CTL", x = "Normalized Enrichment Score (NES)", y = "") + 
  pathway_theme

plot_bp
