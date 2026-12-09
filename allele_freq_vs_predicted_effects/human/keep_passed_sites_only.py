import gzip
import sys

filt_sites_filepath = sys.argv[1]
tab_filepath = sys.argv[2]
outfile = sys.argv[3]

filt_sites_info = dict()
with gzip.open(filt_sites_filepath, "rt") as f:
    for line in f:
        chrom, pos, ref, alt, filt = line.split()
        filt_sites_info[(chrom, int(pos), ref, alt)] = filt

parsed = set()
with gzip.open(tab_filepath, "rt") as f_in:
    with gzip.open(outfile, "wt") as f_out:
        header = f_in.readline()
        f_out.write(header)
        for line in f_in:
            chrom, pos, ref, alt, *rest = line.split()
            key = (chrom, int(pos), ref, alt)
            if key in parsed:
                sys.exit("Duplicate site found in tab file: " + str(key))
            parsed.add(key)
            if key in filt_sites_info:
                if filt_sites_info[key] == "PASS":
                    f_out.write(line)
            else:
                sys.exit("Site not found in filtered sites info file: " + str(key))
