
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
import sys
import pandas as pd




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
        userFILEaligned_idx = fasta.index("userFILEaligned.txt")
        out_fasta_path = fasta[:userFILEaligned_idx]
    else:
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
This is a helper method for the function "generate_colors_html_file".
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
        try:
            for ind in range(actual_start_ind, min(actual_start_ind + 10, len(sequence_and_color_ind_pairs))):
                curr_letter, curr_color_ind = sequence_and_color_ind_pairs[ind]
                curr_color = colorsstep[int(curr_color_ind) - 1]
                html = html + (
                    f"""<b><font face='Courier New' color='black' size=+1><span style='background: {curr_color};'>{curr_letter}</span></font></b>""") + "\n"
            html = html + "</td>"
        except:
            error = " html_row_indexes_and_letters: Unexpected error occured - " + str(sys.exc_info()[0])
            logging.error(error)
    return html


def generate_colors_html_file(selection4site_path, html_output_path, run_id):
    '''
    :param run_id:
    :param selection4site_path:
    :param html_output_path: A path for the html output
    :return: writes to an html file presenting codon Ka/Ks scores color-coded on the linear sequence
    '''
    sequence_and_color_ind_pairs = get_sequence_and_color_ind_pairs(selection4site_path)
    if sequence_and_color_ind_pairs==[]:
        logging.debug(f'No data from {selection4site_path}, so not writing to html and exiting from function "generate_colors_html_file"')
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
                html = html + html_row_indexes_and_letters(sequence_and_color_ind_pairs, curr_indexes)
            html = html + ("</table><br><br><br><b><u>Legend:</u><br><br>") + "\n"
            selection_scale_message = """The selection scale:</b><br>
    <table border=0 cols=1 width=310>
    <tr><td align=left>
    <font face='Courier New' color='black' size=+1>
    <span style='background: #FFBD00;'>&nbsp;1&nbsp;</span><span style='background: #FFFF78;'>&nbsp;2&nbsp;</span><span style='background: #FFFFFF;'>&nbsp;3&nbsp;</span><span style='background: #FCEDF4;'>&nbsp;4&nbsp;</span><span style='background: #FAC9DE;'>&nbsp;5&nbsp;</span><span style='background: #F07DAB;'>&nbsp;6&nbsp;</span><span style='background: #A02560;'>&nbsp;7&nbsp;</span></font></font></center>
    </td></tr><tr><td>Positive selection&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;Purifying selection</td></tr></table></body></html>"""

            html = html + selection_scale_message
            COLOR_HTML.write(html)
            logging.debug("successfully generated colors.html file")
    except:
        error = "generate_colors_html_file - Unexpected error occured:"+ str(sys.exc_info()[0])
        logging.error(error)
        
def create_scores_and_json_for_ngl_viewer(workind_directory,selection4site_path,scores_path,json_path,pdbFile,pdb_identifier=''):
    if pdb_identifier != '':
        logging.debug('No PDB file. Downloading PDB file...')
        import urllib.request
        url = 'http://files.rcsb.org/download/' + pdb_identifier + '.pdb'
        # Download the file from `url` and save it locally under `file_name`:
        with urllib.request.urlopen(url) as response, open(pdbFile, 'wb') as out_file:
            data = response.read() # a `bytes` object
            out_file.write(data)
        logging.debug(f'Downloaded PDB file successfully to {pdbFile}')
    # creating scores file
    with open(scores_path,'w') as out_f:
        out_f.write('ResInd,Score\n')
        with open(selection4site_path) as in_f:
            for line in in_f:
                line_l = line.strip().split('\t')
                to_write = f'{line_l[0]},{line_l[2]}\n'
                out_f.write(to_write)
    # creating json file
    import json
    with open(f'{workind_directory}/chain.txt') as chain_f:
        chain = chain_f.read()
    with open(f'{workind_directory}/pdb_ID.txt') as pdbID_f:
        pdb_ID = pdbID_f.read()
    json_dict = {"chainId":chain,"scoresFile":scores_path.split('/')[-1],"jobTitle":pdb_ID,"pdbFile":pdbFile.split('/')[-1]}
    with open(json_path,'w') as json_f:
        json.dump(json_dict,json_f)
        
def change_output_html(data_path, run_number):
    html_path = os.path.join(data_path,"output.html")
    WEBSERVER_URL = 'https://selecton.tau.ac.il'
    res_path = os.path.join(WEBSERVER_URL,"results", run_number)
    colors_path = os.path.join(res_path,"colors.html")
    Ka_Ks_score = os.path.join(res_path,"kaks.res")
    msa_res_amino = os.path.join(res_path,"AMINO.names.msa")
    msa_res_codon = os.path.join(res_path,"DNA.names.msa")
    tree = os.path.join(res_path,"kaks4site.tree")
    global_results = os.path.join(res_path,"globalResult.txt")
    log_file = os.path.join(res_path,"kaks4site.log")

    with open(html_path, 'w') as f:
        f.write(f'''
            <html><head>
            <meta http-equiv="cache-control" content="no-cache, must-revalidate, post-check=0, pre-check=0" />
            <meta http-equiv="cache-control" content="max-age=0" />
            <meta http-equiv="expires" content="0" />
            <meta http-equiv="expires" content="Tue, 01 Jan 1980 1:00:00 GMT" />
            <meta http-equiv="pragma" content="no-cache" />
            <title>Selecton Job #{run_number}</title>
            <meta charset="utf-8">
            <!--<meta name="viewport" content="width=device-width, initial-scale=1">-->
            <link rel="stylesheet" href="{WEBSERVER_URL}/css/style.css">

            </head>
            <body bgcolor="#FFF5EE">
            <table  width=100%  bgcolor="#400080"> <tr><td>
            <table  border=0 cols=6 width=450 bgcolor="#400080" cellpadding=1 cellspacing=0 >
            <tr>
            <td align=center><a href="/index.html" id=menu target=_top>HOME</a></td>
            <td align=center><a href="/overview.html"  id=menu target=_top>OVERVIEW</a></td>
            <td align=center><a href="/gallery.html"  id=menu target=_top>GALLERY</a></td>
            <td align=center><a href="/faq.html"  id=menu target=_top>FAQ</a></td>
            <td align=center><a href="/credits.html"  id=menu target=_top>CREDITS</a></td>
            </tr>
            </table>
            </td><tr></table>
            <H1 align=center>Selecton Job Status Page - FINISHED</h1>
            <blockquote>
            <p><font face=Verdana size=2>
            <br><b>Selecton has finished processing your request.<br><font size=+1>
            <a href ={WEBSERVER_URL}/faq.html#q13 target=stat_faq>Your job status is:</a> Finished <br> 
            </font>
            <br><br>
            If you wish to view these results at a later time without recalculating
            them, please bookmark this page. The results will be kept on the server for three months.
            </font></p>
            <h4><font face=Verdana><u>Final Results:</u></h4>
            <a href={colors_path}>View Color Coded Selecton Results </a>  <br> 
            <a href={Ka_Ks_score}>Codon Ka/Ks scores (numerical values)</a>  <br> 
            <a href={msa_res_amino}>Amino Acid Multiple Sequence Alignment (in Fasta format)</a>  <br> 
            <a href={msa_res_codon}> Codon Multiple Sequence Alignment (in Fasta format)</a>  <br> 
            <a href={tree}>Phylogenetic Tree</a>  <br> 
            <a href={global_results}>Likelihood and parameters of Selecton run</a>  <br> 
            <a href={log_file}>Log-file of Selecton run</a>  <br> 
            <p>
            Please <a href="mailto:TAU BioSequence <bioSequence@tauex.tau.ac.il>?subject=Selecton%20Run%20No:%201629014616">report any problem</a> in case of need.
            </p>
        ''')
        f.flush()        
'''
def pdb_transform(data_path,amino_unaligned_path,pdb_identifier=''):
    from Bio import PDB
    logging.debug('In PDB function')
    pdb_path = os.path.join(data_path,'pdb_FILE.txt')
    seq_name_path = os.path.join(data_path,'msa_SEQNAME.txt')
    with open(seq_name_path) as in_seq_name:
        seq_name = in_seq_name.read().strip()
    # Checking that the PDB input is ok, and if pdb file is not supplied, download it
    if pdb_identifier != '':
        logging.debug('No PDB file. Downloading PDB file...')
        import urllib.request
        url = 'http://files.rcsb.org/download/' + pdb_identifier + '.pdb'
        # Download the file from `url` and save it locally under `file_name`:
        with urllib.request.urlopen(url) as response, open(pdb_path, 'wb') as out_file:
            data = response.read() # a `bytes` object
            out_file.write(data)
        logging.debug(f'Downloaded PDB file successfully to {pdb_path}')
    
    #Parsing the PDB file to retrive the PDB sequence
    parser = PDB.PDBParser() # PDB.MMCIFParser() depends if you want cif (cif currently not supported) or pdb https://biopython.org/wiki/The_Biopython_Structural_Bioinformatics_FAQ  
    structure = parser.get_structure('PHA-L', pdb_path)    
    polypeptidebuilder = PDB.PPBuilder()
    prot_seq = [pp.get_sequence() for pp in polypeptidebuilder.build_peptides(structure)]
    pdb_aa_seq = str(prot_seq[0]) # Amino acid sequence of the PDB file
    logging.debug('Parsed PDB file successfully')
    # Get the reference sequence from the user's input and write the pdb and the user's sequence to a fasta file
    recs_to_write=[]
    pdb_rec = Bio.SeqRecord.SeqRecord(Bio.Seq.Seq(pdb_aa_seq),id='PDB_reference')
    recs_to_write.append(pdb_rec)
    input_recs = Bio.SeqIO.parse(amino_unaligned_path,'fasta')
    for rec in input_recs:
        if rec.id == seq_name:
            recs_to_write.append(rec)
            break
    assert len(recs_to_write) == 2, 'Query sequence name was not found in the input fasta file'
    input_mafft_path = os.path.join(data_path,'input_and_PDB_unaligned.fasta')
    Bio.SeqIO.write(recs_to_write,input_mafft_path,'fasta')
    logging.debug('Wrote sequences to fasta file for alignment')
    
    # run mafft
    output_mafft_path = os.path.join(data_path,'input_and_PDB_aligned.fasta')
    mode = 'amino'
    cmd = f'bash;module load mafft/7.419;mafft --auto --{mode} {input_mafft_path} > {output_mafft_path}'
    mafft_exit_code = subprocess.run(cmd, shell=True)
    logging.debug(f'Ran MAFFT with command {cmd}. Exit code: {mafft_exit_code}')
    
    # Creating a dictionary that maps the unaligned pdb index with the unaligned user sequence (needed in order to change the PDB file)

    pdb_seq_unaligned = str(recs_to_write[0].seq)
    #user_seq_unaligned = str(recs_to_write[1].seq)
    aligned_recs = list(Bio.SeqIO.parse(output_mafft_path,'fasta'))
    pdb_seq_aligned = str(aligned_recs[0].seq)
    user_seq_aligned = str(aligned_recs[1].seq)
    
    dic_user = {} #Key - ind user_seq, value - ind user_seq_raw
    ind_raw = 0
    for ind,s in enumerate(user_seq_aligned):
        if s == '-':
            continue
       # print(user_seq_raw[ind_raw] == s)
        dic_user[ind] = ind_raw
        ind_raw += 1
    logging.debug(f'dic_user:\n{dic_user}')    
    dic_pdb_user = {} #from pdb_seq_raw to user_seq_raw - this is what we need key - ind pdb_seq_raw value ind of user_seq_raw
    ind_user = 0
    for ind,s in enumerate(pdb_seq_aligned):
        if pdb_seq_aligned[ind] == pdb_seq_unaligned[ind_user]:
            if dic_user.get(ind,-1)!=-1:
                dic_pdb_user[ind_user] = dic_user.get(ind)
            ind_user += 1
    logging.debug(f'dic_pdb_user:\n{dic_pdb_user}')
    
    # Parsing kaks file to get its values
    logging.debug('Parsing kaks file...')
    kaks_path = os.path.join(data_path,'kaks.res')
    df = pd.read_csv(kaks_path, skiprows=6, header=None,delimiter='\t')
    kaks = df[2].values
    logging.debug(f'kaks: {kaks}')
     
    # Changing the PDB file
    
    na_temp = 'n ' #when the ref seq temp is not known (indel with pdb seq).
    f_in = open(pdb_path,'r')
    pdb_mod_path = os.path.join(data_path,'pdb_kaks_FILE.txt') 
    f_out = open(pdb_mod_path,'w')
    aa_list = []
    temp_list = []
    aa_num = -1
    ind_pdb_seq_raw = -1
    for line in f_in:
        if line.startswith('ATOM'):
            tmp = [x for x in line.split(' ') if x!='']
            temp_list.append(tmp[10])
            if aa_num!=tmp[5]:
                ind_pdb_seq_raw += 1
                if ind_pdb_seq_raw == 0:
                    print(line)
                aa_num = tmp[5]
                aa3_tmp = tmp[3]
                aa3_tmp = tmp[3][0] + tmp[3][1:].lower()
                aa_list.append(Bio.Data.IUPACData.protein_letters_3to1[aa3_tmp])            
            temp = tmp[10]
            if dic_pdb_user.get(ind_pdb_seq_raw,-1)!=-1:
                if ind_pdb_seq_raw == 0:
                    print(ind_pdb_seq_raw)
                tmp[10] = str(kaks[dic_pdb_user.get(ind_pdb_seq_raw)])
                rep = "%.3f" % kaks[dic_pdb_user.get(ind_pdb_seq_raw)]+' '
            else:
                tmp[10] = str(na_temp)
                rep = str(na_temp)
            f_out.write(line.replace(' '*abs(5-len(temp))+temp+' ',rep))
            continue
        f_out.write(line)
            
    f_in.close()
    f_out.close()
     '''       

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
    logging.debug(f'The sequences are aligned')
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
    logging.debug(f'{app_arg} {iCAS_arg} {epsilon_arg} {tree_arg} {branch_len_arg}')
    subprocess.check_output(f'cd {data_path}', shell=True)
    subprocess_cmd(f'cd {data_path} ; {app_arg} {iCAS_arg} {epsilon_arg} {tree_arg} {branch_len_arg}')
    generate_colors_html_file(data_path+"/selection4Site.txt", data_path+"/colors.html", run_id)
    # PDB
    selection4site_path = f'{data_path}/selection4Site.txt'
    logging.debug(f'selection4site_path: {selection4site_path}')
    scores_path = f'{data_path}/selecton.scores'
    logging.debug(f'scores_path: {scores_path}')
    json_path = f'{data_path}/job_info.json'
    logging.debug(f'json_path: {json_path}')
    output_html= f'{data_path}/output.html'
    old_pdbFile = f'{data_path}/pdb_FILE.txt'
    new_pdbFile = f'{data_path}/pdb_FILE.ent'
    os.rename(old_pdbFile,new_pdbFile)
    logging.debug(f'pdb_path: {new_pdbFile}')
    pdb_id_path = os.path.join(data_path,'pdb_ID.txt')
    logging.debug(f'pdb_id_path: {pdb_id_path}')
    with open(pdb_id_path) as in_f:
        pdb_id = in_f.read().strip()
        logging.debug(f'pdb_id: {pdb_id}')
    logging.debug('Calling the function "create_scores_and_json_for_ngl_viewer"')
    create_scores_and_json_for_ngl_viewer(data_path,selection4site_path,scores_path,json_path,new_pdbFile,pdb_id)
    logging.debug("changing results page")

    change_output_html(data_path, run_id)


# command example python mail_sel.py --rp 'D:/university/software/Selecton/webserver/old/gilloe$

@click.command()
@click.option('--rp', default='', help='Selecton results path.')
def main_sel_click(rp):
    logging.basicConfig(filename=rp + '/main_sel.log', level=logging.DEBUG,
                        format='%(asctime)s %(levelname)-8s %(message)s',
                        datefmt='%Y-%m-%d %H:%M:%S')
    main_sel(rp)


if __name__ == '__main__':
    main_sel_click()

