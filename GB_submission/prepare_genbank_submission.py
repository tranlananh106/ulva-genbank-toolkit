import csv
import re
from pathlib import Path

# Input/output settings ----------------------------------------------
project_folder = Path(__file__).resolve().parent  # Folder containing this script.
metadata_path = project_folder / "TableS2_specimenlist_2023.csv"
sequence_path = project_folder / "rbcl_Korea_all.fas"
output_folder = project_folder / "outputs" / "revised"
gene = "rbcl"
modifiers_path = output_folder / "modifiers_file.txt"
fasta_path = output_folder / f"{gene}_GB_upload.fasta"
feature_path = output_folder / f"{gene}_feature_DRAFT.txt"
report_path = output_folder / "matching_report.csv"


def extract_seq_metadata(csv_f):
##function that collect sequence information (identifier, organism name, locality) from csv file Table S2 \
# and put it in a dictionary###
## 2. output a modifiers file with detail(voucher specimen, locality,...) on each sequeance and a dictionary???
    dict_modifiers = {}
    out_modifiers = []
    header = ["Sequence_ID", "Strain", "Specimen_voucher","Country", "Lat_Lon", "Collection_date"]
    out_modifiers.append(header)
    for line in csv_f:
        seq_ID = line["ID"]
        species = line["Species"]
        collection_code = f'{line["Alternative code"]}'
        specimen_voucher = line["ID"]
        country = "South Korea:" + line["Locality"][:-13]  # Remove the final 13 characters: ", South Korea".
        lat_lon = line["Latitude"] + ", " + line["Longitude"]
        collection_date = "-".join([line["Day"], line["Month"], line["Year"]]) if line["Day"] else "-".join([line["Month"], line["Year"]])
        tufa = line["TuA"]
        rbcl = line["rbcL"]
        its = line["ITS"]
        modifier = [seq_ID, collection_code, specimen_voucher, country, lat_lon, collection_date]
        dict_modifiers[seq_ID] = [seq_ID, species, collection_code, specimen_voucher, country, lat_lon, collection_date, tufa, rbcl, its]
        out_modifiers.append(modifier)
    # print(list(dict_modifiers.items()))
    with open(modifiers_path, "w", encoding="utf-8", newline="") as file:
        writer = csv.writer(file, delimiter="\t")
        writer.writerows(out_modifiers)
    return dict_modifiers

def extract_seq(csv_f):
    ##function to get sequence from fasta file###
    dict_seq = {}
    for i in range (0, len(csv_f), 2):
        name = str(csv_f[i]).rstrip()
        if name.startswith(">"):
            if name.startswith(">JNU"):
                # JNU is the herbarium specimen-code prefix; keep the ID before any suffix.
                end_pos = name.find("_")
                if end_pos == -1:
                    seq_ID = name[1:]
                elif end_pos != -1:
                    seq_ID = name[1:end_pos]
            elif "_R_" in name:
                # _R_ marks reverse-direction sequences; the ID follows it, e.g. >_R_JNU0705.
                # Reverse-direction sequences must already be reverse-complemented before this step.
                # This removes the header prefix only; it does not reverse-complement the DNA.
                end_pos = name[4:].find("_")
                if end_pos == -1:
                    seq_ID = name[4:]
                else:
                    seq_ID = name[4:(end_pos + 4)]
            else:
                seq_ID = name[1:]
                #print(f'3{seq_ID}')
            seq = csv_f[i + 1]
        input_records.append([name[1:], seq_ID, seq.rstrip()])
        dict_seq[seq_ID] = seq.rstrip()
    # print(list(dict_seq.items()))
    return dict_seq

def look_seq(dict_meta, dict_seq, gene=""):
    """Match FASTA sequences to specimen metadata; return matched metadata and DNA.

    dict_meta: metadata keyed by specimen ID.
    dict_seq: DNA sequences keyed by cleaned FASTA ID.
    gene: marker to check, e.g. "rbcl".

    Example:
        dict_meta["JNU0705"] = ["JNU0705", "Ulva lacinulata", ...]
        dict_seq["JNU0705"] = "AGTAAA..."
    """
    dict = {}
    matched_pairs = []  # Track assignments for the report.
    match = [] # to record the match names between 2 dicts
    not_presence = []  #to record the not presence names in the excel file
    for key_meta, value_meta in dict_meta.items():
        for key in dict_seq.keys():
            if gene == "tufa":
                gene_presence = value_meta[7]  # tufA value from the CSV's "TuA" column.
            elif gene == "rbcl":
                gene_presence = value_meta[8]  # rbcL value from the CSV's "rbcL" column.
            else:
                gene_presence = value_meta[9]  # ITS
            # NONE means this gene was not successfully sequenced for the specimen.
            # This check still allows blank values and REMOVE.
            if "NONE" not in gene_presence:
                # 1. Exact match between the FASTA ID and specimen ID.
                if key == key_meta:
                    dict[key] = [key] + dict_meta[key] +  [dict_seq[key]]  #why + works but not .append?
                    #add key in the beginning to compare keys 
                    match.append(key_meta)
                    matched_pairs.append([key, key_meta])
                # 2. FASTA ID occurs within the alternative collection code.
                elif key in value_meta[2]: #value_meta[2]: collection code(alternative code)
                    dict[key_meta] = [key] + dict_meta[key_meta] + [dict_seq[key]]
                    match.append(key_meta)
                    matched_pairs.append([key, key_meta])
                    #print(dict[key_meta])
                else:
                    # 3. Compare letter prefixes and numbers after removing underscores.
                    # Use the code after '('; also try dropping its first two prefix letters.
                    key_without_ = key.replace("_", "")
                    #seperate letter and number in the names
                    key_split = re.split(r'(\d+)',key_without_)  #\d+ matches 1-or-more digits.
                    value_meta_voucher = value_meta[2].split("(")
                    if len(value_meta_voucher) > 1:
                        value_meta_without_ = value_meta_voucher[1].replace("_", "")
                        value_meta_split = re.split(r'(\d+)',value_meta_without_)
                        #print(value_meta_split)
                        if (key_split[0] == value_meta_split[0] and int(key_split[1]) == int(value_meta_split[1]))\
                            or (key_split[0] == value_meta_split[0][2:] and int(key_split[1]) == int(value_meta_split[1])):  #key_split[0][2:]: rmv "LA", for rbcL
                            dict[key_meta] = [key] + dict_meta[key_meta] + [(dict_seq[key])]
                            #print(dict[key_meta])
                            match.append(key_meta)
                            matched_pairs.append([key, key_meta])
            else:
                if key_meta not in not_presence:
                    not_presence.append(key_meta)
    not_match = set(dict_meta.keys()) - set(match) - set(not_presence)
    # Optional checks: specimens marked NONE, unmatched specimens, unique matched specimens.
    # print(len(not_presence), not_presence)
    # print(len(not_match), not_match)
    # print(len(set(match)), set(match))
    matching_report(input_records, matched_pairs, dict)
    return dict


def matching_report(input_records, matched_pairs, matched_records):
    """Write input-to-specimen matches and explain why sequences were excluded."""
    # Dictionaries keep the last input for a repeated ID; report earlier inputs as replaced.
    latest_input = {}
    for index, record in enumerate(input_records):
        latest_input[record[1]] = index
    with open(report_path, "w", encoding="utf-8", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(["input_id", "normalized_id", "matched_specimen_id", "output_id", "reason_for_exclusion"])
        for index, (input_id, key, dna) in enumerate(input_records):
            if latest_input[key] != index:
                writer.writerow([input_id, key, "", "", "replaced_by_later_input_with_same_normalized_id"])
                continue
            specimens = [pair[1] for pair in matched_pairs if pair[0] == key]
            if not specimens:
                writer.writerow([input_id, key, "", "", "no_eligible_metadata_match"])
            for specimen in specimens:
                kept = specimen in matched_records and matched_records[specimen][0] == key
                reason = "" if kept else "replaced_by_later_sequence_for_same_specimen"
                writer.writerow([input_id, key, specimen, specimen if kept else "", reason])


def format_fasta(dict, gene=""):
## input = output of func look_seq??
# 1. output a text file (fasta) which corresponse to GB format
###>SEQ1 [organism=Gallus gallus] [specimen-voucher=booted bantam] doublesex and mab-3 related transcription factor 1 (DMRT1)
###CCGGCGGCGGGCAAGAAGCTGCCGCGTCTGCCCAAGTGTGCCCGCTGCCGCAACCACGGCTACTCCTCGCCGCTGAAGGGGCACAAGCGGTTCTGCATGTGGCGGGACTGCCAGTGCAAGAAGTGCAGCCTGATCGCCGA
    out_fasta = []
    if gene == "tufa":
        gene_detail = "elongation factor Tu (tufA) gene, partial cds; chloroplast"
    elif gene == "rbcl":
        gene_detail = "chloroplast rbcL gene for ribulose-1,5-bisphosphate carboxylase/oxygenase large subunit, partial cds"
    else:
        gene_detail = "internal transcribed spacer 1, 5.8S ribosomal RNA, internal transcribed spacer 2, partial and complete sequence"
    for key in dict.keys():
        organism = dict[key][2]
        specimen_voucher = dict[key][4]
        #country = dict[key][4]
        seq = dict[key][-1]
        #Order: seq_ID(voucher_specimen), seq_ID, species, collection_code, specimen_voucher, country, lat_lon, sal, collection_date,
        # dict_modifiers[seq_ID] = [seq_ID, species, collection_code, specimen_voucher, country, lat_lon, collection_date, tufa, rbcl, its]
        # tufa, rbcl, its, sequence
        identifier = f">{key} [organism={organism}] [specimen_voucher={specimen_voucher}] {gene_detail}"
        out_fasta.append(identifier)
        out_fasta.append(seq)
    with open(fasta_path, "w", encoding="utf-8") as textfile:
        for element in out_fasta:
            textfile.write(element + "\n")

def format_feature_f(dict, gene=""):
    ##3. Feature file
    #>Features	seq1
    #1	>534	CDS
	#    		product	cytochrome c oxidase subunit 1
    out_fasta = []
    if gene == "tufa":
        gene_detail = "tufA"
        product = "Elongation factor Tu"
    elif gene == "rbcl":
        gene_detail = "rbcL"
        product = "ribulose-1,5-bisphosphate carboxylase/oxygenase large subunit"
    else:
        gene_detail = "internal transcribed spacer 1, 5.8S ribosomal RNA, internal transcribed spacer 2"
    for key in dict.keys():
        seq = dict[key][-1]
        len_seq = len(seq)
        line1 = f">Feature\t{key}"
        line2 = f"<1\t>{len_seq}\tgene\n\t\tgene\t{gene_detail}"
        line3 = f"1\t{len_seq}\tCDS\n\ttransl_table\t11\n\tcodon_start\t1\n\tproduct\t{product}"
        out_fasta.append(line1)
        out_fasta.append(line2)
        out_fasta.append(line3)
    with open(feature_path, "w", encoding="utf-8") as textfile:
        for element in out_fasta:
            textfile.write(element + "\n")

# Read the existing CSV; do not overwrite it from the Excel version.
output_folder.mkdir(parents=True, exist_ok=True)
with open(metadata_path, "r", encoding="utf-8-sig", newline="") as f:
    df = csv.DictReader(f)
    dict_metadata = extract_seq_metadata(df)
print("Metadata specimens:", len(dict_metadata))

# Read the original two-line FASTA format.
input_records = []
with open(sequence_path, "r", encoding="utf-8-sig") as sequence:
    line = sequence.readlines()
dict_seq = extract_seq(line)
print("Input sequences:", len(input_records))

x = look_seq(dict_metadata, dict_seq, gene=gene)
y = format_fasta(x, gene=gene)
z = format_feature_f(x, gene=gene)
print("Output sequences:", len(x))
print("Matching report:", report_path)
# Feature-table tabs, CDS boundaries and codon_start remain historical assumptions.
