import pandas as pd
import pytest

from sistr.src.serovar_prediction import (
    SerovarPredictor,
    fix_serogroup_spellings,
    serovar_table,
)
from sistr.src.serovar_prediction.constants import WZX_FASTA_PATH, WZY_FASTA_PATH


def _allele_serogroups():
    names = set()
    for path in (WZX_FASTA_PATH, WZY_FASTA_PATH):
        with open(path) as fh:
            names.update(line.strip().split('|')[-1] for line in fh if line.startswith('>'))
    return names


def test_misspelled_serogroups_are_corrected():
    sg = set(serovar_table()['Serogroup'])
    assert not {'l', 'Y1', 'R '} & sg
    assert {'I', 'Y', 'R'} <= sg


def test_corrected_serogroups_exist_in_the_allele_databases():
    assert {'I', 'Y', 'R'} <= _allele_serogroups()


def test_duplicate_row_is_dropped():
    df = serovar_table()
    assert (df['Serovar'] == 'II 48:d:z6').sum() == 1


def test_fix_serogroup_spellings_only_touches_serogroup():
    df = pd.DataFrame({
        'Serovar': ['A', 'B', 'C', 'C', 'D'],
        'Serogroup': ['l', 'Y1', 'R ', 'R', 'B'],
        'H1': ['x', 'x', 'x', 'x', 'x'],
    })
    fixed = fix_serogroup_spellings(df)
    assert list(fixed['Serogroup']) == ['I', 'Y', 'R', 'B']
    assert list(fixed['Serovar']) == ['A', 'B', 'C', 'D']


@pytest.mark.parametrize('serovar,serogroup,h1,h2', [
    ('Karamoja', 'R', 'z41', '1,2'),
    ('Hisingen', 'Y', 'a', '1,5,7'),
    ('Fitzroy', 'Y', 'e,h', '1,5'),
    ('Dahlem', 'Y', 'k', 'e,n,z15'),
    ('Australia', 'Y', 'l,v', '1,5'),
    ('Toucra', 'Y', 'z', '1,5'),
    ('Isaszeg', 'Y', 'z10', 'e,n,x'),
])
def test_serovars_in_corrected_serogroups_can_be_predicted(serovar, serogroup, h1, h2):
    predictor = SerovarPredictor(blast_runner=None, subspecies='enterica')
    predictor.serogroup = serogroup
    predictor.h1 = h1
    predictor.h2 = h2
    assert serovar in (predictor.predict_serovar_from_antigen_blast() or '').split('|')
