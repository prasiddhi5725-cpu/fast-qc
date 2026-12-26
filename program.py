import argparse
import gzip
import sys
from plot import plot_position_mean,plot_read_lengths,plot_gc_percentage

def main():
    parser=argparse.ArgumentParser(description="Upload a file in .fastq format.")
    parser.add_argument("-i","--input",required=True,help="Input a file in fastq format")
    parser.add_argument("--input2",default=None,help="Second input file in fastq format")
    parser.add_argument("-t","--threshold",type=int, help="Choose the quality threshold for you file", default=20)
    parser.add_argument("-o","--output",default="filtered.fastq", help="Output file")
    parser.add_argument("--output2",default=None, help="Output file for second input")
    parser.add_argument("--plot",action="store_true",help="Save quality and read length plots")
    parser.add_argument("--verbose",action="store_true",help="Show individual data for all reads")
    parser.add_argument("--prefix",default="",help="Prefix for plot file names")
    args=parser.parse_args()
    uploaded_file=args.input
    uploaded_file2=args.input2
    quality_threshold=args.threshold
    output_file=args.output
    output_file2=args.output2

    if uploaded_file is None:
        print("Error: No input file specified.")
        sys.exit(1)
    
    if uploaded_file2 is None and output_file2 is not None:
        print("Warning: You have specified an output file for the second input, but no second input file was provided. The output file will not be created.")

    if uploaded_file2 is not None and output_file2 is None:
        print("Warning: You have specified a second input file, but no output file was provided for it. The output will be saved to 'filtered2.fastq' by default.")
        output_file2 = "filtered2.fastq"

    inputs=[uploaded_file]
    outputs=[output_file]

    if uploaded_file2 is not None:
        inputs.append(uploaded_file2)
        outputs.append(output_file2)

    for names in outputs:
        if names in inputs:
            print("Error: Input and output file names must be different.")
            sys.exit(1)

    if uploaded_file2 is None:
        print("Single-end mode selected.")
        line_number,total_bases,n_count,total_score,gc_count,read_length_list,read_gc_list,passed_reads,low_quality_reads,q_20,q_30,position_total,position_count,correct_file=process_file(uploaded_file,quality_threshold,output_file,args.verbose)
        if correct_file:
            print_report(line_number,total_bases,n_count,total_score,gc_count,read_length_list,read_gc_list,quality_threshold,passed_reads,low_quality_reads,q_20,q_30,position_total,position_count,args.verbose)

            if args.plot:
                means=list(position_mean(position_total,position_count))
                positions=list(range(1,len(means)+1))
                plot_position_mean(positions,means,args.prefix+"quality_plot.png")
                plot_read_lengths(read_length_list,args.prefix+"read_length_plot.png")
                plot_gc_percentage(read_gc_list,args.prefix+"gc_plot.png")

        if not correct_file:
            print("Warning!!",output_file,"is incomplete.")
            sys.exit(1)

    else:
        print("Paired-end mode selected.")
        process_paired(uploaded_file,uploaded_file2,output_file,output_file2,quality_threshold,args.verbose)

def open_fastq(filename):
    if filename.endswith(".gz"):
        return gzip.open(filename,"rt",encoding="utf-8")
    return open(filename,"r",encoding="utf-8")

def process_file(filename,quality_threshold,output_file,verbose):

    line_number=0
    correct_file=True
    total_bases=0
    n_count=0
    read_length_list=[]
    gc_count=0
    total_score=0

    low_quality_reads=0
    passed_reads=0

    q_20=0
    q_30=0

    read_gc_list=[]

    position_total=[]
    position_count=[]

    with open_fastq(filename) as open_file, open(output_file,"w") as out_file:
        for line in open_file:
            line=line.strip()
            
            if line=="":
                continue

            if line_number % 4==0:
                header=line

            elif line_number % 4==1:
                original_sequence=line
                sequence=line.upper()
                read_length=len(sequence)
                read_n=sequence.count("N")
                read_gc, read_identified=calculate_gc(sequence)

                read_gc_percentage=gc_percentage(read_gc,read_identified)

                total_bases+=read_length
                n_count+=read_n
                
                read_length_list.append(read_length)
                gc_count+=read_gc
        
            elif line_number % 4==2:
                plus=line

            elif line_number % 4==3:
                quality_score=line
                read_number=line_number//4 + 1

                error_validity=validity(header,sequence,plus,quality_score)
                
                if error_validity!="":
                    print("Read",read_number,":",error_validity)
                    correct_file=False
                    break

                individual_score=0
                position=0

                scores=decode_quality(quality_score)
                for score in scores:
                    individual_score+=score
                    total_score+=score

                    if score>=20:
                        q_20+=1
                    if score>=30:
                        q_30+=1

                    if position==len(position_total):
                        position_total.append(0)
                        position_count.append(0)

                    position_total[position]+=score
                    position_count[position]+=1
                    position+=1

                if len(quality_score)>0:
                    mean_individual_score=individual_score/len(quality_score)
                else:
                    mean_individual_score=0

                if mean_individual_score<quality_threshold:
                    low_quality_reads+=1
                else:
                    passed_reads+=1
                    out_file.write(header + "\n")
                    out_file.write(original_sequence + "\n")
                    out_file.write(plus +"\n")
                    out_file.write(quality_score + "\n")
                if read_identified>0:
                    read_gc_list.append(read_gc_percentage)

                if verbose:    
                    print("Mean quality of read",read_number,":",round(mean_individual_score,2))
                    print("GC % for read",read_number,"is: ",read_gc_percentage)

            if line!="":
                line_number+=1
    
    if correct_file and line_number==0:
        print("The file is empty.")
        correct_file=False

    if correct_file and line_number%4!=0:
        print("The number of lines is not a multiple of 4.")
        correct_file=False

    return line_number,total_bases,n_count,total_score,gc_count,read_length_list,read_gc_list,passed_reads,low_quality_reads,q_20,q_30,position_total,position_count,correct_file

def calculate_gc(sequence):
    gc=sequence.count("G")+sequence.count("C")
    identified=len(sequence)-sequence.count("N")
    return gc,identified
def gc_percentage(gc,identified):
    if identified!=0:
        return (gc/identified)*100
    else:
        return 0
 
def decode_quality(quality):
    scores=[]
    for char in quality:
        scores.append(ord(char)-33)
    return scores

def validity(header,sequence,plus,quality_score):
    if not header.startswith ("@"):
        return "Header must start with @ ."
    if not plus.startswith("+"):
        return "Third line must start with + ."
    if len(sequence)!=sequence.count("A")+sequence.count("T")+sequence.count("G")+sequence.count("C")+sequence.count("N"):
        return "The sequence contains invalid characters ."
    if len(sequence)!=len(quality_score):
        return "Sequence and quality lengths differ ."
    return ""

def position_mean(position_total,position_count):
    mean=[]
    for i in range(len(position_total)):
        mean.append(round(position_total[i]/position_count[i],2))
    return mean

def print_report(line_number,total_bases,n_count,total_score,gc_count,read_length_list,read_gc_list,quality_threshold,passed_reads,low_quality_reads,q_20,q_30,position_total,position_count,verbose):
    total_reads=line_number//4
    actual_bases=total_bases-n_count
    if actual_bases>0:
        file_gc_percentage=(gc_count/actual_bases)*100
        print("GC content is:",round(file_gc_percentage,2),"% .")
    else:
        file_gc_percentage=0
        print("The file contains only unknown bases.")
        
    print("Maximum read length is: ", max(read_length_list))
    print("Minimum read length is: ",min(read_length_list))
    print("The average read length is: ", round(sum(read_length_list)/len(read_length_list),2))

    print("Total number of reads is: ",total_reads)
    print("Total number of bases is: ", total_bases)
    print(n_count," bases were unidentified.")
    print(actual_bases,"bases were identified as nucleotide bases.")
    
    print("Quality threshold: ",quality_threshold)
    print("Reads passed: ",passed_reads)
    print("Reads removed: ",low_quality_reads)

    if total_bases>0:
        average_quality=total_score/total_bases
        print("Average quality score (Phred) is: ", round(average_quality,2))
        q_20_percentage=(q_20/total_bases)*100
        q_30_percentage=(q_30/total_bases)*100
        print("Bases with Q20 or higher: ", round(q_20_percentage,2),"%")
        print("Bases with Q30 or higher: ", round(q_30_percentage,2),"%")

    if len(read_gc_list)>0:
        print("GC content statistics:")
        minimum_gc=min(read_gc_list)
        maximum_gc=max(read_gc_list)
        average_gc=sum(read_gc_list)/len(read_gc_list)
        print("Minimum GC content: ", round(minimum_gc,2))
        print("Maximum GC content: ", round(maximum_gc,2))
        print("Average GC content: ", round(average_gc,2))
    else:
        print("No reads with identified bases to calculate GC content statistics.")

    if verbose:
        for i in range (len(read_length_list)):
            print("Read",i+1,"length:", read_length_list[i])
        print("Mean quality per position:")
        means=position_mean(position_total,position_count)
        for i in range (len(means)):
            print("Mean of position",i+1,"is:",means[i])

def paired_process_fastq_file(file):
    line_number = 0
    headers = []
    sequences = []
    pluses = []
    qualities = []

    for line in file:
        line = line.strip()
        if not line:
            continue
        if line_number % 4 == 0:
            headers.append(line)
        elif line_number % 4 == 1:
            sequences.append(line)
        elif line_number % 4 == 2:
            pluses.append(line)
        elif line_number % 4 == 3:
            qualities.append(line)
        line_number += 1

    return headers, sequences, pluses, qualities

def paired_check_fastq_format(headers, sequences, pluses, qualities):
    for i in range(len(headers)):
        if not headers[i].startswith("@"):
            return "One or both input files do not have the correct FASTQ format. i.e., the header line does not start with '@'."
    for i in range(len(pluses)):
        if not pluses[i].startswith("+"):
            return "One or both input files do not have the correct FASTQ format. i.e., the plus line does not start with '+'."
    for i in range(len(sequences)):
        if len(sequences[i])!=len(qualities[i]):
            return "One or both input files do not have the correct FASTQ format. i.e., the sequence line and quality line do not have the same length."
        if len(sequences[i])!=sequences[i].count("A")+sequences[i].count("C")+sequences[i].count("G")+sequences[i].count("T")+sequences [i].count("N"):
            return "One or both input files do not have the correct FASTQ format. i.e., the sequence lines do not contain only valid nucleotide characters."
    return ""

def paired_check_read_names(headers_1, headers_2):
    if len(headers_1)!=len(headers_2):
        return "R1 has " + str(len(headers_1)) + " reads but R2 has " + str(len(headers_2)) + " reads."
  
    for i in range(len(headers_1)):
        name_1=headers_1[i].split()[0].split("/")[0]
        name_2=headers_2[i].split()[0].split("/")[0]
        if name_1!=name_2:
            return "The two input files do not have the same reads."
    return ""

def paired_output_filtered_reads(headers_1, sequences_1, pluses_1, qualities_1, headers_2, sequences_2, pluses_2, qualities_2, output_1, output_2, threshold, verbose=False):
    pairs_checked=0
    pairs_kept=0
    pairs_dropped=0

    
    print("Both input files have the correct FASTQ format.")

    output_file_1=open(output_1,"w")
    output_file_2=open(output_2,"w")

    for i in range(len(qualities_1)):
        scores_1=[]
        scores_2=[]
        for k in range(len(qualities_1[i])):
            score_1=ord(qualities_1[i][k])-33
            scores_1.append(score_1)
        for k in range(len(qualities_2[i])):
            score_2=ord(qualities_2[i][k])-33
            scores_2.append(score_2)
        pairs_checked+=1
        if len(scores_1)==0 or len(scores_2)==0:
            print("Warning: One or both reads at index",i,"have no quality scores. This read will be removed from the output file for both the files.")
            pairs_dropped+=1
            continue
        average_quality_score_1=sum(scores_1)/len(scores_1)
        average_quality_score_2=sum(scores_2)/len(scores_2)
        if verbose:
            print("Quality scores for read",i+1,"in read 1:",scores_1)
            print("Quality scores for read",i+1,"in read 2:",scores_2)
            print("Average quality score for read",i+1,"in read 1 is",average_quality_score_1)
            print("Average quality score for read",i+1,"in read 2 is",average_quality_score_2)

            if average_quality_score_1<threshold or average_quality_score_2<threshold:
                print("Warning: The average quality score for read",i+1,"in read 1 is",average_quality_score_1,"and in read 2 is",average_quality_score_2,"which is below the threshold of",threshold,". This read will be removed from the output file for both the files.")

        if average_quality_score_1<threshold or average_quality_score_2<threshold:
            pairs_dropped+=1

        else:
            pairs_kept+=1
            output_file_1.write(headers_1[i]+"\n")
            output_file_1.write(sequences_1[i]+"\n")
            output_file_1.write(pluses_1[i]+"\n")
            output_file_1.write(qualities_1[i]+"\n")

            output_file_2.write(headers_2[i]+"\n")
            output_file_2.write(sequences_2[i]+"\n")
            output_file_2.write(pluses_2[i]+"\n")
            output_file_2.write(qualities_2[i]+"\n")

    print("Total number of pairs checked:",pairs_checked)
    print("Total number of pairs kept:",pairs_kept)
    print("Total number of pairs dropped:",pairs_dropped)

    output_file_1.close()
    output_file_2.close()

def process_paired(file1,file2, output_1, output_2, threshold, verbose):
    with open_fastq(file1) as file_1, open_fastq(file2) as file_2:
        headers_1, sequences_1, pluses_1, qualities_1 = paired_process_fastq_file(file_1)
        headers_2, sequences_2, pluses_2, qualities_2 = paired_process_fastq_file(file_2)
        error_1=paired_check_fastq_format(headers_1, sequences_1, pluses_1, qualities_1)
        if error_1!="":
            print("Error found in the first input file:", error_1)
            sys.exit(1)
        
        error_2=paired_check_fastq_format(headers_2, sequences_2, pluses_2, qualities_2)
        if error_2!="":
            print("Error found in the second input file:", error_2)
            sys.exit(1)

        error_3=paired_check_read_names(headers_1, headers_2)
        if error_3!="":
            print("Error found when checking read names:", error_3)
            sys.exit(1)

    paired_output_filtered_reads(headers_1, sequences_1, pluses_1, qualities_1, headers_2, sequences_2, pluses_2, qualities_2, output_1, output_2, threshold, verbose)

if  __name__=="__main__":
    main()
