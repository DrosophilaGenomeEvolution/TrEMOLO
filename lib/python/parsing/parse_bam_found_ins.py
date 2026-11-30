import pysam
import os
import sys
import argparse
import csv
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow"))
from genomic_alignment import ALIGNMENT_COLUMNS, alignment_metadata


parser = argparse.ArgumentParser(description="parse bam file to get sequence of insertion, at specific position in bed file", formatter_class=argparse.ArgumentDefaultsHelpFormatter)

#MAIN ARGS
parser.add_argument("bam_file", metavar='<bam-file>', option_strings=['bam-file'], type=argparse.FileType('r'),
                    help="Input bam file")

parser.add_argument("bed_file", metavar='<bed-file>', type=argparse.FileType('r'),
                    help="")


#OPTION
parser.add_argument("-f", "--flank-size", dest="flank_size", type=int, default=30,
                    help="flanking size sequence for get TSD.")
parser.add_argument("-r", "--rd_num", dest='rd_num', type=argparse.FileType('w'), default=None,
                    help="Output file read name and num read support")
parser.add_argument("--insertion-fasta", type=argparse.FileType('w'), default=None,
                    help="Optional companion FASTA containing insertion sequences without read flanks")
parser.add_argument("--provenance", type=argparse.FileType('w'), default=None,
                    help="Companion TSV mapping emitted sequences to reads or VCF origin")
parser.add_argument("-m", "--max_distance", dest='max_distance', type=int, default=30,
                    help="Maximum distance to group SV together.")
parser.add_argument("--fetch-window", type=int, default=1,
                    help="Reference bases around the breakpoint to fetch supporting reads")
parser.add_argument("-s", "--min-size-percent", dest="min_size_percent", type=int, default=0.9,
                    help="minimum percentage of TE size.")
args = parser.parse_args()
if min(args.fetch_window, args.max_distance, args.flank_size) < 0:
    parser.error("fetch window, matching distance and flank size must be non-negative")

name_bamfile = args.bam_file
name_bedfile = args.bed_file.name
rd_num_file  = args.rd_num
provenance = None
if args.provenance is not None:
    provenance = csv.writer(args.provenance, delimiter="\t", lineterminator="\n")
    provenance.writerow(("query_id", "event_id", "read_id", "sequence_origin") + ALIGNMENT_COLUMNS)
flank_size = args.flank_size

min_size_percent = args.min_size_percent
max_distance     = args.max_distance

bamfile = pysam.AlignmentFile(name_bamfile, "rb")
befile  = open(name_bedfile, "r")


for line in befile:

    #format bed requier chom, start, end, name, size, seq
    chrom   = line.split("\t")[0]
    start   = int(line.split("\t")[1])
    end     = int(line.split("\t")[2])
    name    = line.split("\t")[3]
    size    = int(line.split("\t")[4])
    bed_seq = line.rstrip("\r\n").split("\t")[5]
    is_insertion = name.split(":")[1] == "<INS>"

    read_name = 'unknown'

    #print("NAME: ", name)
    number_read_support = 1
    # Only reads carrying an insertion contain the inserted bases. For a
    # deletion the explicit VCF reference allele supplies the sequence.
    reads = ()
    if is_insertion:
        reads = bamfile.fetch(chrom, max(start - args.fetch_window, 0),
                              min(start + args.fetch_window, bamfile.get_reference_length(chrom)))
    for read in reads:
        start_query     = read.query_alignment_start
        reference_start = read.reference_start
        seq             = read.seq
        read_name       = read.query_name
        
        count_ref  = 0 #nombre de nucleotide sur la ref avant d'atteindre le site d'insertion
        count_read = 0
        for tupl in read.cigartuples:
            
            if tupl[0] in [0, 2, 3, 7, 8]: # Reference-consuming CIGAR operations
                count_ref  += tupl[1]

            if tupl[0] in [0, 1, 7, 8, 4]: # Query-consuming CIGAR operations
                count_read += tupl[1]

            #if we have found INS to a good position
            if tupl[0] == 1 and tupl[1] > (size*min_size_percent) and abs((reference_start + count_ref)-start) < max_distance:
                
                if seq :
                    pos_min = max((count_read-tupl[1])-flank_size, 0)
                    pos_max = min((count_read+flank_size), len(seq))
                    seq_te_tsd = seq[count_read-tupl[1]:count_read]
                    fk_L = seq[pos_min:pos_min+flank_size]
                    fk_R = seq[pos_max-flank_size:pos_max]
                    seq_full = seq[pos_min:pos_max]
                    seq_vr = seq_full
                    #seq_vr = seq[count_read-tupl[1]:count_read] #get SEQ INS in reads
                    if rd_num_file != None:
                        rd_num_file.write(f'{name.split(":")[4]}:{read_name}:{number_read_support}:{len(seq_full)}:trs0\n')

                    print(">" + name + ":" + str(number_read_support))
                    print(seq_vr)
                    if provenance is not None:
                        metadata = alignment_metadata(read.flag)
                        provenance.writerow((name + ":" + str(number_read_support), name.split(":")[4], read.query_name, "read_sequence", *(metadata[key] for key in ALIGNMENT_COLUMNS)))
                    if args.insertion_fasta is not None:
                        args.insertion_fasta.write('>' + name + ':' + str(number_read_support) + '\n' + seq_te_tsd + '\n')
                    number_read_support += 1

    #Put the sequence report by sniffles
    if number_read_support == 1:
        if rd_num_file != None :
            rd_num_file.write(f'{name.split(":")[4]}:{read_name}:{number_read_support}:{len(bed_seq)}:snf-type1\n')
    else :
        if rd_num_file != None:
            rd_num_file.write(f'{name.split(":")[4]}:read_name_snffles_origin:{0}:snf-type2\n')

    print(">" + name + ":" + str(0))
    print(bed_seq)
    if provenance is not None:
        # This VCF allele is not necessarily the last scanned read's sequence.
        # Sniffles 2 may have constructed it from several reads.
        metadata = alignment_metadata(sequence_origin="vcf_reported")
        provenance.writerow((name + ":0", name.split(":")[4], ".", "vcf_reported", *(metadata[key] for key in ALIGNMENT_COLUMNS)))
    if args.insertion_fasta is not None and is_insertion:
        args.insertion_fasta.write('>' + name + ':0\n' + bed_seq.strip() + '\n')

if args.insertion_fasta is not None:
    args.insertion_fasta.close()
if args.provenance is not None:
    args.provenance.close()









