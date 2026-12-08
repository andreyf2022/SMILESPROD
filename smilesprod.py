#! /usr/bin/env python3

import itertools
import numpy as np
import pandas as pd
import re
import sys
from rdkit import Chem


def reader(inpath, usecols=None):
    '''
    Read SMILES fragments in .csv or .xlsx sheet into a DataFrame
    '''
    # autodetect filetype
    if re.match('.*\.csv$', inpath):
        reader = pd.read_csv
    elif re.match('.*\.xlsx$', inpath):
        reader = pd.read_excel
    else:
        raise ValueError('Input file path must be *.csv or *.xlsx')
    # read sheet into a DataFrame and remove blank rows
    inputdf = reader(inpath, header=None, names=usecols, usecols=usecols)
    inputdf = inputdf.dropna(how='all')
    return(inputdf)


def inputdf2smiles_lists(inputdf):
    '''
    Create a list of lists of SMILES fragments from the inputdf DataFrame.

    Each inner list contains variants of the same fragment.
    '''
    inputd = inputdf.to_dict(orient='list')
    # remove empty cells
    inputd = {k: [x for x in v if x is not np.nan] for k, v in inputd.items()}
    smiles_lists = inputd.values()
    return(smiles_lists)


def move_dummy2end(smiles, dummyLeft='\*', dummyRight='\[At\]'):
    '''
    Move left and/or right dummy atom to the left/right end of the SMILES
    string, respectively.
    '''
    # check which dummy atom(s) the input smiles string contains
    hasDummyLeft = re.match('.*' + dummyLeft + '.*', smiles)
    hasDummyRight = re.match('.*' + dummyRight + '.*', smiles)
    # create pattern for the desired output smiles
    pattern = '.*'
    pattern = '^' + dummyLeft + pattern if hasDummyLeft else '^' + pattern
    pattern = pattern + dummyRight + '$' if hasDummyRight else pattern + '$'
    # randomize smiles until it matches the desired pattern
    while not re.match(pattern, smiles):
        mol = Chem.MolFromSmiles(smiles)
        smiles = Chem.MolToSmiles(mol, doRandom=True)
    return(smiles)


def strip_dummy(smiles, dummyLeft='\*', dummyRight='\[At\]'):
    '''
    Strip off dummy atoms from the smiles string
    '''
    smiles = re.sub(dummyLeft, '', smiles)
    smiles = re.sub(dummyRight, '', smiles)
    return(smiles)


def smilesprod(smiles_lists, outfile=sys.stdout, suffix='mol_'):
    '''
    Print concatenated Cartesian product of smiles fragment sets

    Arguments
    smiles_lists: sets of fragments in a list of lists of smiles
    outfile: a file object
    suffix: this string + integer index is appended to the output smiles

    Value: None; this function is called to prints smiles
    '''
    iterator = itertools.product(*smiles_lists, repeat=1)
    for i, combination in enumerate(iterator):
        smiles = ''.join(combination)
        smiles += ' ' + suffix + str(i + 1)
        print(smiles, file=outfile)


def main(inpath, outfile=sys.stdout, suffix='mol_',
         dummyLeft='\*', dummyRight='\[At\]'):
    '''
    Print concatenated Cartesian product of smiles fragment sets read from
    inpath

    Arguments
    inpath: path to input .csv or .xlsx file containing smiles fragment sets
    outfile: a filepath or STDOUT (default)
    suffix: label for output smiles; numbers appended automatically to suffix; defaults to "mol_"
    dummyLeft: pattern of the dummy atom on the left end; defaults to "\*"
    dummyRight: pattern of the dummy atom on the right end; defaults to "\[At\]"

    Value: None; this function is called to prints smiles

    Details
    The input .csv or the first sheet of the input .xlsx contains sets of
    fragments in smiles strings.  Each fragment set is in a separate column.
    After the Cartesian product of these sets are taken, each product smiles
    string is concatenated and labeled with a numbered suffix. Columns must
    not have a header.
    '''
    # check if an input file path was given
    if inpath is None:
        return(None)
    # read fragment sets in input file into list of lists of smiles strings
    inputdf = reader(inpath)
    smiles_lists = inputdf2smiles_lists(inputdf)
    # move dummy atoms to ends and strip them off
    def dummy_helper(smiles):
        val = move_dummy2end(smiles, dummyLeft, dummyRight)
        val = strip_dummy(val, dummyLeft, dummyRight)
        return(val)
    smiles_lists = [[dummy_helper(x) for x in l] for l in smiles_lists]
    # take Cartesian product of fragment sets
    def helper(outfile):
        val = smilesprod(smiles_lists, outfile=outfile, suffix=suffix)
        return(val)
    if outfile is sys.stdout: # print product to STDOUT
        helper(outfile)
    else:                     # print product to outfile
        with open(outfile, 'w') as f:
            helper(f)


# The following code is executed when the script is called from the command
# line
if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('input', help='input *.csv or *.xlsx file; must be specified',
                        default=None)
    parser.add_argument('-o', '--output',
                        help='output file; defaults to STDOUT', default=sys.stdout)
    parser.add_argument('-s', '--suffix',
                        help='numbered suffix for output smiles; numbers appended automatically to suffix; defaults to "mol_"',
                        default='mol_')
    parser.add_argument('-l', '--dummyLeft',
                        help='pattern of the dummy atom on the left end; defaults to "\*"', default='\*')
    parser.add_argument('-r', '--dummyRight',
                        help='pattern of the dummy atom on the right end; defaults to "\[At\]"', default='\[At\]')
    args = parser.parse_args()
    main(inpath=args.input, outfile=args.output, suffix=args.suffix)
