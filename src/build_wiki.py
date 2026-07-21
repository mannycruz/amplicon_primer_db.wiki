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
		md_str.append(value)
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
	return "[" + link_name + "](" + link_dest + ")" 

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
			data_values.append("|")
		data_row = convert_to_table_row(data_values)
		data_row = data_row + "\n"
		data_row_final = data_row_final + data_row
		data_values = []
	
	#data_row = convert_to_table_row(data_values)
	table_data = [header_row, init_row, data_row_final]

	return table_data


def create_home_page(ref_df, outdir):
	# Get unique regions and create table
	print(os.getcwd())
	print(os.path.join(outdir, "Home.md"))
	md = open(os.path.join(outdir, "Home.md"), "w")

	# Heading
	md.write("Welcome to the amplicon_primer_db wiki!\n\n")

	# Summary table
	md.write("## 16S Overview:\n\n")
	# Automate this like i did in home link table i think
	ref_df_16s = ref_df[ref_df["gene"] == "16S"]
	summary_table = create_home_summary_table(ref_df_16s)
	for row in summary_table:
		md.write(row)
		md.write("\n")

	md.write("\n")

	#TODO: Make tables for 18S and ITS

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
		for gene in genes:
			md.write("# " + gene + "\n\n")

			md.write("## Number of references available for each metric:\n\n")

			# Summarize how many metrics are available for each sequencing type
			refs = ref_df[ref_df["application"] == application]
			metrics_avail = refs[["best_metrics","primer_regions"]]
			metric_counts = metrics_avail.value_counts()

			metrics_avail["forward_region"] = metrics_avail["primer_regions"].str[1:2]
			metrics_avail["reverse_region"] = metrics_avail["primer_regions"].str[-1]
			metrics_avail_sorted = metrics_avail.sort_values(by = ['forward_region', 'reverse_region'])

			colnames = ['Metric']
			colnames.extend(metrics_avail["primer_regions"].unique().tolist())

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
							refs_avail = create_link(refs_avail, colname)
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
	md.close()



if __name__ == "__main__":
	# Read in the references file
	ref_df = load_references(REFERENCE_FILE)

	# Create home directory page
	create_home_page(ref_df, OUTPUT_DIR)

	# Create page for each application
	create_pages(ref_df, OUTPUT_DIR)

	# Create 16S, 18S, ITS landing pages
