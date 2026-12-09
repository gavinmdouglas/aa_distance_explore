
from math import exp
import sys
import os
import gzip
from collections import defaultdict


# Parse aaDist output files and compute w(i,j) for every pair of amino acids,
# based on the PAML-formatted amino acid distance files and the fit a and b parameters that were output.
def read_paml_dist(file_path):
    aadist = {}
    dist_lines = []
    with open(file_path, 'r') as read_fh:
        for line in read_fh:
            fields = line.strip().split()
            if len(fields) == 0:
                continue

            # Check whether first element is numeric.
            if fields[0].replace('.', '', 1).isdigit():
                fields = [float(f) for f in fields]
                dist_lines.append(fields)
            elif fields[0] == 'A':
                aa_order = fields
                if len(aa_order) != 20:
                    sys.exit(f"Unexpected amino acid order line: {line.strip()}")
            elif fields[0] == 'Ala':
                continue
            else:
                sys.exit(f"Unexpected line format: {line.strip()}")

    row_aa = aa_order[1:]
    col_aa = aa_order[:19]

    for row_i in range(len(dist_lines)):
        for col_i in range(len(dist_lines[row_i])):
            aa1 = row_aa[row_i]
            aa2 = col_aa[col_i]
            aadist[(aa1, aa2)] = float(dist_lines[row_i][col_i])

    return aadist


# Read mapping of raw to clean dist type names.
metric_map_file = "/Users/gavin/Drive/research/aa_distance/aa_distance_zenodo/aa_metrics/metrics_raw_to_clean.tsv.gz"
metric_map = {}
with gzip.open(metric_map_file, 'rt') as f:
    headerline = f.readline()
    for line in f:
        line = line.strip().split('\t')
        raw = line[0]
        clean = line[1]
        metric_map[raw] = clean

        if clean == "Grantham (orig.)":
            metric_map[raw] = "Grantham"
        elif clean == "Miyata (orig.)":
            metric_map[raw] = "Miyata"

# Read in all AADist output parameters per distance type and alignment.
aadist_params = defaultdict(dict)
with gzip.open('/Users/gavin/Drive/research/aa_distance/aa_distance_zenodo/PAML_workflow/focal_out_subsamples11_20.tsv.gz', 'rt') as param_fh:
    headerline = param_fh.readline().strip().split('\t')
    lineage_index = headerline.index('lineage')
    distance_type_index = headerline.index('distance_type')
    subsample_num_index = headerline.index('subsample_num')
    a_index = headerline.index('a')
    b_index = headerline.index('b')
    kappa_index = headerline.index('kappa')
    tree_length_dS_index = headerline.index('tree_length_dS')
    tree_length_dN_index = headerline.index('tree_length_dN')

    for line in param_fh:
        line = line.strip().split('\t')
        lineage = line[lineage_index]
        distance_type = line[distance_type_index]

        if distance_type == "Standard M0 (no AAdist)":
            continue 

        subsample = 'subsample' + line[subsample_num_index]
        a = float(line[a_index])
        b = float(line[b_index])
        kappa = float(line[kappa_index])
        tree_length_dS = float(line[tree_length_dS_index])
        tree_length_dN = float(line[tree_length_dN_index])

        aadist_params[distance_type][(lineage, subsample)] = {
            'a': a,
            'b': b,
            'kappa': kappa,
            'tree_length_dS': tree_length_dS,
            'tree_length_dN': tree_length_dN,
        }


header = ['lineage', 'subsample', 'disttype', 'max_dist', 'aa1', 'aa2', 'dist', 'omega', 'a', 'b', 'kappa', 'tree_length_dS', 'tree_length_dN']

outfile = "/Users/gavin/OneDrive/research/aa_distance/aa_distance_zenodo/PAML_workflow/parsed_aaDist_omega_distribution.tsv.gz"
with gzip.open(outfile, 'wt') as out_fh:
    out_fh.write('\t'.join(header) + '\n')

    paml_dir = "/Users/gavin/Drive/research/aa_distance/aa_distance_zenodo/aa_metrics/paml_format_dist_consistent"
    paml_dist_files = os.listdir(paml_dir)
    for file_path in paml_dist_files:
        if not file_path.endswith('.txt'):
            continue
        disttype_raw = file_path.split('.')[0]
        disttype_raw = disttype_raw.replace('-', '.')
        disttype = metric_map[disttype_raw]
        aadist = read_paml_dist(os.path.join(paml_dir, file_path))

        max_dist = max(aadist.values())

        for (lineage, subsample), params in aadist_params[disttype].items():
            a = params['a']
            b = params['b']
            kappa = params['kappa']
            tree_length_dS = params['tree_length_dS']
            tree_length_dN = params['tree_length_dN']

            for (aa1, aa2), dist in aadist.items():
                dist_weighted = (-1 * b * dist) / max_dist
                omega = a * exp(dist_weighted)
                outline = [lineage, subsample, disttype, max_dist, aa1, aa2, dist, omega, a, b, kappa, tree_length_dS, tree_length_dN]
                out_fh.write('\t'.join(map(str, outline)) + '\n')
