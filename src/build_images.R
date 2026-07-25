library(dplyr)
library(tidyverse)
library(ggplot2)

# DATA FXNS ---------------------------------

format_references <- function(ref_df, g) {
	ref_df <- filter(ref_df, gene == g)
	if (g == "16S") {
		# Order by V regions and associated numbers
		ref_df$fwd_region <- sapply(ref_df$primer_regions, function(x) substr(x, 2, 2))
		ref_df$rev_region <- sapply(ref_df$primer_regions, function(x) substr(x, nchar(x), nchar(x)))
		#print(ref_df %>% arrange(fwd_region, rev_region) %>% select(fwd_region, rev_region, primer_regions) %>% unique)
		ref_df <- ref_df %>% 
			arrange(fwd_region, rev_region) %>%
			mutate(primer_regions = factor(.$primer_regions, levels = unique(.$primer_regions)))
	}
	return(ref_df)
}

# PLOT FXNS ---------------------------------

application_colors <- list(
	"Freshwater" = "#66d1d1",
	"Marine" = "#16324f",
	"Gut" = "#9e3d5a",
	"Skin" = "#ac707b",
	"Soil" = "#a8b8a5",
	"Vaginal" = "#a97c5a",
	"Oral" = "#e1bac2",
	"Plant" = "#506a40"
)

create_overview_plot <- function(ref_df, g) {
	# Re-format for plot
	ref_df <- group_by(ref_df, primer_regions, application) %>%
		summarize(n_references = n()) %>%
		mutate(application = factor(application, levels = c(
			"Freshwater",
			"Marine",
			"Soil",
			"Plant",
			"Gut",
			"Oral",
			"Skin",
			"Vaginal"
		)))

	p <- ggplot(ref_df, aes(x = primer_regions, y = n_references, fill = application)) +
		geom_bar(stat = "identity", position = "stack") +
		theme_minimal() +
		theme(legend.position = "right", panel.grid = element_blank()) +
		xlab(paste(g, "Regions")) +
		ylab("References") +
		labs(fill = "Application") +
		scale_fill_manual(values = application_colors)

	ggsave(filename = paste0("src/images/", g,"_overview.png"), plot = p, width = 1.5, height = .5, units = "in", scale = 5.5)
}


# MAIN ----------------------------------------

ref_path <- "./src/references.tsv"

references <- read_tsv(ref_path)
genes_available <- unique(references$gene)

for (gene in genes_available) {
	ref_formatted <- format_references(references, gene)
	create_overview_plot(ref_formatted, gene)
}
