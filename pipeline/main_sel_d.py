# -*- coding: utf-8 -*-
"""
Created on Wed Mar 18 11:05:32 2020

@author: gillo
"""
import os
import click
import logging
from ast import literal_eval
import subprocess
import Bio
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
import Bio.SeqIO
import re
import fileinput
import math


# define Python user-defined exceptions
class Error(Exception):
    """Base class for other exceptions"""
    pass


class DivisionBy3Error(Error):
    """Raised when at least one sequence has a length that is not divisible by 3"""
    pass


class IllegalAlphabetError(Error):
    """Raised when illegal alphabet character exist"""
    pass


class EmptyFastaFileError(Error):
    """Raised when the fasta file is empty"""
    pass

def subprocess_cmd(command):
    process = subprocess.Popen(command,stdout=subprocess.PIPE, shell=True)
    proc_stdout = process.communicate()[0].strip()
    return proc_stdout

def header_to_int(fasta, aligned, tree=False):
    in_fasta = Bio.SeqIO.parse(fasta, 'fasta')
    for rec in in_fasta:
        logging.debug(rec)
        break
    logging.debug(in_fasta)
    fasta_as_dict = Bio.SeqIO.to_dict(Bio.SeqIO.parse(fasta, 'fasta'))
    logging.debug(fasta_as_dict.keys())
    header_to_int_dict = {}
    for i, k in enumerate(fasta_as_dict):
        header_to_int_dict[fasta_as_dict[k].id] = str(i + 1)
        fasta_as_dict[k].id = str(i + 1)
        fasta_as_dict[k].name = ""
        fasta_as_dict[k].description = ""
    if aligned:
        logging.debug('61: {fasta}')
        userFILEaligned_idx = fasta.index("userFILEaligned.txt")
        out_fasta_path = fasta[:userFILEaligned_idx]
    else:
        logging.debug('65: {fasta}')
        userFILEunaligned_idx = fasta.index("DNA.names.msa")
        out_fasta_path = fasta[:userFILEunaligned_idx]
    Bio.SeqIO.write(fasta_as_dict.values(), out_fasta_path + "DNA.msa", 'fasta')
    logging.debug('L60')
    logging.debug(tree)
    if tree:
        logging.debug(out_fasta_path)
        subprocess.check_output(f'cp {out_fasta_path}tree_FILE.txt {out_fasta_path}tree_as_DNA.msa.txt', shell=True)

        in_tree = open(out_fasta_path + "tree_FILE.txt", 'r')
        tree_str = in_tree.read()
        logging.debug(tree_str)
        in_tree.close()
        new_lines = []
        for line in fileinput.input(out_fasta_path + "tree_as_DNA.msa.txt", inplace=True):
            line = line.rstrip()
            if not line:
                continue
            for f_key, f_value in header_to_int_dict.items():
                if f_key in line:
                    line = line.replace(f_key, f_value)
            new_lines.append(line)
        subprocess.check_output(f'rm {out_fasta_path}tree_as_DNA.msa.txt', shell=True)
        tree_outf = open(out_fasta_path + "tree_as_DNA.msa.txt", 'w')
        tree_outf.write(''.join(new_lines + ['\n']))
        tree_outf.close()


def DNA_fasta_checker(fasta, align_status):
    """DNA_fasta_checker accepts two inputs: a DNA fasta file and a string ('aligned'/'unaligned').
        Returns True if the sequences are of equal length, which means that the sequences are aligned; otherwise, returns False.
        DNA_fasta_checker also runs the following tests:
        - In case of an unaligned fasta file, only A/C/T/G/N characters are allowed ; otherwise raises IllegalAlphabetError
        - In case of an aligned fasta file, only A/C/T/G/N/- characters are allowed ; otherwise raises IllegalAlphabetError
        - The length of each sequence in the file must be divisible by 3; otherwise raises DivisionBy3Error
        """

    logging.debug('Checking fasta file validity')
    try:
        if os.stat(fasta).st_size == 0:
            raise EmptyFastaFileError
    except EmptyFastaFileError:
        logging.debug("Fasta file is empty")
    try:
        logging.debug(f'Reading input fasta: {fasta}')
        in_f = Bio.SeqIO.parse(fasta, 'fasta')
    except IOError:
        logging.debug(f'Could not read file: {fasta}')

    fasta_as_dict = Bio.SeqIO.to_dict(in_f)
    seq_lens = {record: len(fasta_as_dict[record].seq) for record in fasta_as_dict}

    SeqsOfEqualLength = all(seq_lens[record] == list(seq_lens.values())[0] for record in seq_lens)

    try:


        if SeqsOfEqualLength:

            for record in seq_lens.keys():
                if align_status == 'aligned':
                    match = re.search(r"[^ACTGN-]", str(fasta_as_dict[record].seq), re.I)
                if align_status == 'unaligned':
                    match = re.search(r"[^ACTGN]", str(fasta_as_dict[record].seq), re.I)

                if seq_lens[record] % 3 != 0:
                    raise DivisionBy3Error
                elif match:
                    raise IllegalAlphabetError
                    # if match.group(0) == '-':
                    #     userFILEunaligned_idx = fasta.index("userFILEunaligned.txt")
                    #     out_fasta_path = fasta[:userFILEunaligned_idx]
                    #     subprocess.check_output(f'cp {fasta} {out_fasta_path}userFILEaligned.txt',shell=True)
                    #     return True
                    # raise IllegalAlphabetError

            logging.debug(f'File OK')
            logging.debug(f'The sequences are of equal lengths')
            if SeqsOfEqualLength and align_status == 'unaligned':
                logging.debug(f'The sequences are unaligned')
                return False
            else:
                logging.debug(f'The sequences are aligned')
                return True
        else:
            for record in seq_lens.keys():
                if align_status == 'aligned':
                    match = re.search(r"[^ACTGN-]", str(fasta_as_dict[record].seq), re.I)
                if align_status == 'unaligned':
                    match = re.search(r"[^ACTGN]", str(fasta_as_dict[record].seq), re.I)

                if seq_lens[record] % 3 != 0:
                    raise DivisionBy3Error
                elif match:
                    raise IllegalAlphabetError

            logging.debug(f'File OK')
            logging.debug(f'The sequences are not of equal lengths')
            logging.debug(f'The sequences are unaligned')
            return False


    except DivisionBy3Error:
        logging.debug(f'At least one sequence is not divisible by 3')
        logging.debug(f'The first record with sequence length not divisible by 3 is {record}')

    except IllegalAlphabetError:
        logging.debug("At least one character is outside of legal alphabet A/C/T/G/N")
        logging.debug(f'The first record with illegal DNA letter is: {record}, illegal char: {match.group(0)}')


def fna_to_faa(fna_path, faa_path):
    '''creates a protein fasta file from the DNA fasta file'''
    import Bio.Seq
    with open(fna_path) as f:
        result = ''
        previous_protein = ''
        previous_header = f.readline()
        for line in f:
            if line.startswith('>'):
                result += f'{previous_header}{Bio.Seq.translate(previous_protein)}\n'
                previous_protein = ''
                previous_header = line
            else:
                previous_protein += line.rstrip()
        # don't forget to add last record!
        result += f'{previous_header}{Bio.Seq.translate(previous_protein)}\n'

    with open(faa_path, 'w') as f:
        f.write(result)
    logging.debug(f'Translated fatsa file was written successfully to: {faa_path}')


def create_aa_msa(sequences_f_path, out_msa, program):
    ''' calls the chosen MSA program on the protein fasta file '''
    if program == 'MAFFT':
        cmd = f'bash;module load mafft/7.419;mafft --auto --amino {sequences_f_path} > {out_msa}'
    elif program == 'PRANK':
        cmd = f'bash;prank -protein -d={sequences_f_path} -o={out_msa} -F'
    elif program == 'MUSCLE':
        cmd = f'bash;module load muscle;muscle -in {sequences_f_path} -out {out_msa}'
    elif program == 'CLUSTALW':
        cmd = f'bash;module load clustalw/2.1;clustalw -infile={sequences_f_path} -outfile={out_msa} -output=fasta'
    logging.debug(f'Starting {program} msa. Executed command is:\n{cmd}')
    subprocess.run(cmd, shell=True)
    if program == 'PRANK':  # prank replaces the spaces in the headers with underscores (and adds unwanted extensions to the output file). So we need to replace them back for the next process, and save it in the correct file name.
        with open(out_msa, 'w') as out_f:
            with open(f'{out_msa}.best.fas') as in_f:
                for row in in_f:
                    if row.startswith('>'):
                        row = row.replace('_', ' ')
                    out_f.write(row)


def induce_dna_sequence(aa_seq, dna_seq):
    ''' takes aligned protein sequence and unaligned DNA sequence and returns the aligned DNA sequence '''
    result = ''
    dna_i = 0
    for aa_i in range(len(aa_seq)):
        if aa_seq[aa_i] == '-':
            result += '-' * 3
        else:
            result += dna_seq[dna_i * 3:(dna_i + 1) * 3]
            dna_i += 1
    # fill with trailing gaps so each induced dna sequence is of the same length
    result += (len(aa_seq) * 3 - len(result)) * '-'

    return result


def induce_dna_msa_from_prot_msa(dna_fasta, dna_msa, prot_msa):
    ''' takes unaligned DNA fasta file, and a path to an output of a dna MSA, as well as a protein MSA
    and creates the DNA MSA in the dna_msa path '''
    from Bio import SeqIO
    dna_recs = SeqIO.parse(dna_fasta, 'fasta')
    dna_recs_dict = SeqIO.to_dict(dna_recs)
    dna_seqs_dict = {rec_id: dna_recs_dict[rec_id].seq for rec_id in dna_recs_dict}
    prot_recs = SeqIO.parse(prot_msa, 'fasta')
    prot_recs_dict = SeqIO.to_dict(prot_recs)
    prot_seqs_dict = {rec_id: prot_recs_dict[rec_id].seq for rec_id in prot_recs_dict}
    with open(dna_msa, 'w') as out_f:
        for rec_id in dna_recs_dict:
            induced_dna = induce_dna_sequence(prot_seqs_dict[rec_id], dna_seqs_dict[rec_id])
            out_f.write(f'>{rec_id}\n{induced_dna}\n')


def get_sequence_and_color_ind_pairs(selection4site_path):
    '''
    :param selection4site_path:
    :return: A list of pairs (letter,color_ind) extracted from the selection4site.txt file.
    '''
    pairs = []
    try:
        with open(selection4site_path, "r") as sel4site:
            for line in sel4site:
                data = re.sub(r'\W+', ',', line).split(",")
                pairs.append((data[1], data[2]))
    except:
        logging.debug(f'Could not open {selection4site_path} for reading')
        return []
    logging.debug(f'Succesfully opened {selection4site_path} for reading')
    return pairs


def html_row_indexes_and_letters(sequence_and_color_ind_pairs, curr_indexes):
    '''
This is a helper method for the function "sequence_to_colored_html".
    :param sequence_and_color_ind_pairs: list of pairs of the form (letter, color_ind) for each non-gap loci in the chosen sequence.
    :param curr_indexes: loci indexes to be written to html file, creating one row of indexes and letters.
    :return: html string with corresponding loci indexes and letters.
    '''
    # colors are in ascending order of the corresponding Ka/Ks ratio.
    colorsstep = ["#FFBD00", "#FFFF78", "#FFFFFF", "#FCEDF4", "#FAC9DE", "#F07DAB", "#A02560"]
    html = "<tr>"
    # write indexes for every 10'th index for each row
    for ind in curr_indexes:
        html = html + "<td>"
        html = html + (f"""<font face='Courier New' color='black' size=+1>{ind}<br>""") + "\n"
        html = html + "</td>"
    html = html + "<tr>"  # new row
    # write 50 letters sequence for each row
    for start_ind in curr_indexes:
        actual_start_ind = start_ind - 1
        html = html + "<td>"
        for ind in range(actual_start_ind, min(actual_start_ind + 10, len(sequence_and_color_ind_pairs))):
            curr_letter, curr_color_ind = sequence_and_color_ind_pairs[ind]
            curr_color = colorsstep[int(curr_color_ind) - 1]
            html = html + (
                f"""<b><font face='Courier New' color='black' size=+1><span style='background: {curr_color};'>{curr_letter}</span></font></b>""") + "\n"
        html = html + "</td>"
    return html


def sequence_to_colored_html(selection4site_path, html_output_path, run_id):
    '''
    :param run_id:
    :param selection4site_path:
    :param html_output_path: A path for the html output
    :return: writes to an html file presenting codon Ka/Ks scores color-coded on the linear sequence
    '''
    sequence_and_color_ind_pairs = get_sequence_and_color_ind_pairs(selection4site_path)
    if sequence_and_color_ind_pairs==[]:
        logging.debug(f'No data from {selection4site_path}, so not writing to html and exiting from function "sequence_to_colored_html"')
        return
    try:
        with open(html_output_path, 'w') as COLOR_HTML:
            html = f"""<html>
    <title>Selecton Results: {run_id}</title>
    <body bgcolor='white'><H1 align=center><u>Selecton Results</u></H1><br><br>""" + "\n"
            table_start = """<table border=0 width=780>
            <tr>
            """
            html = html + table_start
            n_rows = math.ceil(len(sequence_and_color_ind_pairs) / 50)  # 50 letters per row
            for row_ind in range(0, n_rows):  # generate each row separately
                curr_indexes = [50 * row_ind + 1 + 10 * i for i in range(5) if
                                50 * row_ind + 10 * i <= len(sequence_and_color_ind_pairs)]
                html = html + html_row_indexes_and_letters(row_ind, sequence_and_color_ind_pairs, curr_indexes)
            html = html + ("</table><br><br><br><b><u>Legend:</u><br><br>") + "\n"
            selection_scale_message = """The selection scale:</b><br>
    <table border=0 cols=1 width=310>
    <tr><td align=left>
    <font face='Courier New' color='black' size=+1>
    <span style='background: #FFBD00;'>&nbsp;1&nbsp;</span><span style='background: #FFFF78;'>&nbsp;2&nbsp;</span><span style='background: #FFFFFF;'>&nbsp;3&nbsp;</span><span style='background: #FCEDF4;'>&nbsp;4&nbsp;</span><span style='background: #FAC9DE;'>&nbsp;5&nbsp;</span><span style='background: #F07DAB;'>&nbsp;6&nbsp;</span><span style='background: #A02560;'>&nbsp;7&nbsp;</span></font></font></center>
    </td></tr><tr><td>Positive selection&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;Purifying selection</td></tr></table></body></html>"""

            html = html + selection_scale_message
            COLOR_HTML.write(html)
    except:
        logging.debug(f'Could not open {html_output_path} for writing in function "sequence_to_colored_html"')



# data_path = 'D:/university/software/Selecton/webserver/old/gilloe/2020-03-18_10_20_18_274570'

def main_sel(data_path):
    run_id = os.path.basename(data_path)
    # logging.debug("At least one character is outside of legal alphabet A/C/T/G/N")
    # logging.debug('inside main sel')
    logging.debug(data_path)
    keys_list_path = data_path + '/keys_list.txt'
    logging.debug(keys_list_path)
    with open(keys_list_path, "r") as text_file:
        l = text_file.readline()
    l = literal_eval(l)  # This is a list with all the fields entered in the Selecton webser$

    '''The fields are: ['MSAprogram', 'GENCODE', 'tree_FILE', 'msa_SEQNAME',
    'pdb_ID', 'chain', 'PRECISION',
    'userFILEunaligned', 'job_title', 'email_add', 'MODEL',
    'pdb_FILE', 'BL', 'userFILEaligned', 'CATEGORIES']'''

    logging.debug(str(l))
    # check user input
    # test non empty file

    fasta_holder = data_path + '/userFILEunaligned.txt', data_path + '/userFILEaligned.txt'
    tree_holder = data_path + '/tree_FILE.txt'
    precision_holder = data_path + '/PRECISION.txt'
    precision_holder_f = open(precision_holder, 'r')
    precision_holder_str = precision_holder_f.read().strip()
    precision_holder_f.close()
    treeFLAG_arg = ""
    branch_len_arg = ""

    logging.debug("L199")
    if os.stat(fasta_holder[0]).st_size != 0:
        logging.debug("L202")

        fasta_holder = fasta_holder[0]
        logging.debug(f'{fasta_holder}')
        alignedFlag = DNA_fasta_checker(fasta_holder, 'unaligned')

    else:
        logging.debug("L208")
        logging.debug(f'{fasta_holder}')
        fasta_holder = fasta_holder[1]
        alignedFlag = DNA_fasta_checker(fasta_holder, 'aligned')

    if not alignedFlag:
        logging.debug("L214")
        with open(f'{data_path}/MSAprogram.txt') as program_f:
            program = program_f.read()
        fna_to_faa(fasta_holder, f'{data_path}/AMINOunaligned.faa')
        create_aa_msa(f'{data_path}/AMINOunaligned.faa', f'{data_path}/AMINO.names.msa', program)
        induce_dna_msa_from_prot_msa(fasta_holder, f'{data_path}/DNA.names.msa', f'{data_path}/AMINO.names.msa')
        fasta_holder = f'{data_path}/DNA.names.msa'

    logging.debug(f'line 243 {fasta_holder}')
    logging.debug(f'line 243 {tree_holder}')
    logging.debug(os.stat(tree_holder).st_size)

    if os.stat(tree_holder).st_size != 0:
        treeFLAG_arg = "-u "
        treeFLAG = True
        tree_holder = data_path + "/tree_as_DNA.msa.txt"
        branch_len_holder = data_path + "/BL.txt"
        branch_len_flag = os.path.exists(branch_len_holder)
        if not branch_len_flag:
            branch_len_arg = "-bn"

    else:
        tree_holder = ""
        treeFLAG = False

    logging.debug(treeFLAG)
    header_to_int(fasta_holder, alignedFlag, tree=treeFLAG)
    fasta_holder = data_path + "/DNA.msa"
    app_arg = "/bioseq/Selecton/selecton.exe"  # path to c++ app
    iCAS_arg = "-i" + " " + fasta_holder  # input codon-aligned sequence (iCAS) file (accepted formats:  Fasta, Clustal)
    epsilon_arg = "-e" + " " + precision_holder_str  # epsilon for likelihood optimization (default=0.1) (the smaller the value, the higher the precision)
    tree_arg = treeFLAG_arg + tree_holder  # input user tree in Newick format
    subprocess.check_output(f'echo pwd', shell=True)
    subprocess.check_output(f'cd {data_path}', shell=True)
    logging.debug(f'calling selecton.exe with the following commands:')
    logging.debug(f'{app_arg} {iCAS_arg} {epsilon_arg} {tree_arg} {branch_len_arg}')
    subprocess.check_output(f'cd {data_path} ; {app_arg} {iCAS_arg} {epsilon_arg} {tree_arg} {branch_len_arg}', shell=True)
    logging.debug(f'selecton.exe finished')
    sequence_to_colored_html(data_path+"/selection4Site.txt", data_path+"/colors.html", run_id)


# command example python mail_sel.py --rp 'D:/university/software/Selecton/webserver/old/gilloe$

@click.command()
@click.option('--rp', default='', help='Selecton results path.')
def main_sel_click(rp):
    logging.basicConfig(filename=rp + '/main_sel.log', level=logging.DEBUG,
                        format='%(asctime)s %(levelname)-8s %(message)s',
                        datefmt='%Y-%m-%d %H:%M:%S')
    logging.debug('inside click')
    main_sel(rp)


if __name__ == '__main__':
    main_sel_click()

