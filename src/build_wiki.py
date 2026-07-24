#!/usr/bin python

import pandas as pd
import os

# GLOBAL --------

REFERENCE_FILE = "src/references.tsv"
OUTPUT_DIR = "./"

# FUNCTIONS -----

def load_references(ref_path):
	ref_df = pd.read_csv(ref_path, sep = "\t")
	return ref_df

def validate_references(ref_df):
	# Make sure no NAs where there shouldn't be
	#TODO
	return None

def convert_to_table_row(values):
	md_str = ["|"]
	for value in values:
		if pd.isna(value):
			value = "Not available"
		md_str.append(str(value))
		md_str.append("|")
	md_str = "".join(md_str)
	return md_str

def define_table_cols(values):
	md_str = ["|"]
	for value in values:
		md_str.append(":-:|")
	md_str = "".join(md_str)
	return md_str

def create_link(link_name, link_dest):
	return "[" + str(link_name) + "](" + str(link_dest) + ")" 

def create_home_summary_table(ref_df):
	# Get unique primer regions and specific primers for column names
	ref_df["primers_all"] = ref_df["primer_regions"] + " (" + ref_df["primer_short"] + ")"
	ref_df["forward_region"] = ref_df["primer_regions"].str[1:2]
	ref_df["reverse_region"] = ref_df["primer_regions"].str[-1:]

	ref_df_sorted = ref_df.sort_values(by = ['forward_region', 'reverse_region'])
	unique_values = list(ref_df_sorted["primers_all"].dropna().unique())
	colnames = ['Region']
	colnames.extend(unique_values)

	header_row = convert_to_table_row(colnames)
	init_row = define_table_cols(colnames)
	
	data_values = ["Applications"]
	for value in unique_values:
		data_values.append(", ".join(
			ref_df_sorted[ref_df_sorted["primers_all"] == value]["application"].unique()
		))
	data_row = convert_to_table_row(data_values)
	table_data = [header_row, init_row, data_row]

	return table_data

def create_home_link_table(ref_df):
	colnames = ['Application']
	all_genes = ref_df['gene'].unique().tolist()
	colnames.extend(all_genes)

	header_row = convert_to_table_row(colnames)
	init_row = define_table_cols(colnames)
	
	applications_alphabetical = sorted(ref_df["application"].unique().tolist())
	data_values = []
	data_row_final = ""
	for application in applications_alphabetical:
		data_values.append(application)
		available_genes = sorted(ref_df[ref_df["application"] == application]["gene"].unique().tolist())
		for gene in available_genes:
			data_values.append("[" + gene + "]" + "(<" + application + "#" + gene + ">)")
		data_row = convert_to_table_row(data_values)
		data_row = data_row + "\n"
		data_row_final = data_row_final + data_row
		data_values = []
	
	#data_row = convert_to_table_row(data_values)
	table_data = [header_row, init_row, data_row_final]

	return table_data


def create_home_page(ref_df, outdir):
	# Get unique regions and create table
	md = open(os.path.join(outdir, "Home.md"), "w")

	# Heading
	md.write("Welcome to the amplicon_primer_db wiki!\n\n")

	genes = ref_df["gene"].unique().tolist()
	for gene in genes:
		md.write("## " + gene + " Overview:\n\n")
		md.write(f'![{gene}_overview_png](src/images/{gene}_overview.png)\n')
		gene_refs = ref_df[ref_df["gene"] == gene]
		summary_table = create_home_summary_table(gene_refs)
		for row in summary_table:
			md.write(row)
			md.write("\n")

		md.write("\n")

	md.write("## Amplicon Sequencing Strategies\n\n")
	home_link_table = create_home_link_table(ref_df)
	for row in home_link_table:
		md.write(row)
		md.write("\n")

	md.close()

def create_pages(ref_df, outdir):
	applications = ref_df["application"].unique().tolist()
	for application in applications:
		# Get all genes available for application
		md = open(os.path.join(outdir, application + ".md"), "w")

		genes = ref_df[ref_df["application"] == application]["gene"].unique().tolist()

		link_str = [(application + "#" + g) for g in genes]
		available_sections = [create_link(x, y) for x,y in zip(genes,link_str)]
		available_sections_str = ", ".join(available_sections)
		md.write("#### Jump to section: " + available_sections_str + "\n\n")

		for gene in genes:
			md.write("# " + gene + "\n\n")

			md.write("## Number of references available for each metric:\n\n")

			# Summarize how many metrics are available for each sequencing type
			gene_refs = ref_df[(ref_df["application"] == application) & (ref_df["gene"] == gene)]
			metrics_avail = gene_refs[["best_metrics","primer_regions"]]
			metric_counts = metrics_avail.value_counts()

			metrics_avail["forward_region"] = metrics_avail["primer_regions"].str[1:2]
			metrics_avail["reverse_region"] = metrics_avail["primer_regions"].str[-1]
			metrics_avail_sorted = metrics_avail.sort_values(by = ['forward_region', 'reverse_region'])

			colnames = ['Metric']
			colnames.extend(metrics_avail_sorted["primer_regions"].unique().tolist())

			header_row = convert_to_table_row(colnames)
			init_row = define_table_cols(colnames)

			metrics_alphabetical = metrics_avail.sort_values(by = ['best_metrics'])["best_metrics"].unique().tolist()

			data_values = []
			data_row_final = ""
			for metric in metrics_alphabetical:
				for colname in colnames:
					if colname == "Metric":
						data_values.append(metric)
					else:
						try:
							refs_avail = str(metric_counts[metric][colname])
							refs_avail = create_link(refs_avail, application + "#" + colname)
						except KeyError as e:
							refs_avail = "0"
						data_values.append(refs_avail)
				data_row = convert_to_table_row(data_values)
				data_row = data_row + "\n"
				data_row_final = data_row_final + data_row
				data_values = []
			
			table_data = [header_row, init_row, data_row_final]

			for row in table_data:
				md.write(row)
				md.write("\n")

			# Create section for each primer combo
			for colname in colnames:
				if colname == "Metric":
					continue
				md.write("## " + colname + "\n\n")

				gene_refs["doi_link"] = [create_link(x,y) for x,y in zip(gene_refs["doi"], gene_refs["link"])]

				table_values = {
					"Metric": "best_metrics",
					"Description": "metric_description",
					"Reference": "doi_link",
					"Primers": "primer_short",
					"Sequences": "primer_long",
					"Sequencing Info": "sequencing_info",
					"Tier": "tier",
					"Tier Note": "tier_reason"
				}

				header_row = convert_to_table_row(table_values.keys())
				init_row = define_table_cols(table_values.keys())

				table_rows = [header_row, init_row]

				for metric in metrics_alphabetical:
					metric_refs = gene_refs[(gene_refs["best_metrics"] == metric) & (gene_refs["primer_regions"] == colname)]
					for index, ref in metric_refs.iterrows():
						row_values = ref[table_values.values()]
						row_data = convert_to_table_row(row_values)
						table_rows.append(row_data)

				for row in table_rows:
					md.write(row)
					md.write("\n")

				md.write("\n")
			
	md.close()

def create_ref_page(ref_df, OUTPUT_DIR):
	md = open(os.path.join(OUTPUT_DIR, "References.md"), "w")

	colnames = ref_df.columns.tolist()
	col_row = convert_to_table_row(colnames)
	init_row = define_table_cols(colnames)
	data = ""
	for index, row in ref_df.iterrows():
		data_row = convert_to_table_row(row[colnames])
		data_row = data_row + "\n"
		data = data + data_row
	
	for row in [col_row, init_row, data]:
		md.write(row)
		md.write("\n")

	md.close()

def create_sidebar(ref_df, outdir):
	md = open(os.path.join(outdir, "_Sidebar.md"), "w")
	md.write("### Navigation\n")
	md.write("* [[Home]]\n")

	applications = sorted(set(ref_df["application"]))

	for application in applications:
		md.write("* [[" + application + "]]\n")

	md.write("* [[References]]\n")

	md.close()

if __name__ == "__main__":
	# Read in the references file
	ref_df = load_references(REFERENCE_FILE)

	# Create home directory page
	create_home_page(ref_df, OUTPUT_DIR)

	# Create page for each application
	create_pages(ref_df, OUTPUT_DIR)

	# Organize references into table
	create_ref_page(ref_df, OUTPUT_DIR)

	# Create sidebar
	create_sidebar(ref_df, OUTPUT_DIR)

