import pandas as pd
import pytest

from sistr.src.serovar_prediction import (
    SerovarPredictor,
    antigen_factors,
    antigen_matches_formula,
)


@pytest.mark.parametrize('formula,required,optional', [
    ('e,n,x', {'e', 'n', 'x'}, set()),
    ('e,n,[x],z15', {'e', 'n', 'z15'}, {'x'}),
    ('e,n,x,[z15]', {'e', 'n', 'x'}, {'z15'}),
    ('[e,n,x]', {'e', 'n', 'x'}, set()),
    ('[e,n,x,z15]', {'e', 'n', 'x', 'z15'}, set()),
    ('1,[2],7', {'1', '7'}, {'2'}),
])
def test_antigen_factors(formula, required, optional):
    assert antigen_factors(formula) == (required, optional)


@pytest.mark.parametrize('called,formula,expected', [
    ('e,n,x', 'e,n,x', True),
    ('e,n,x', 'e,n,z15', False),
    ('e,n,z15', 'e,n,x', False),
    ('e,n,z15', 'e,n,z15', True),
    ('e,n,x', '[e,n,x]', True),
    ('e,n,x', 'e,n,x,[z15]', True),
    ('e,n,x,z15', 'e,n,x,[z15]', True),
    ('e,n,x', 'e,n,[x],z15', False),
    ('e,n,z15', 'e,n,[x],z15', True),
    ('e,n,x,z15', 'e,n,[x],z15', True),
    ('e,n,x', None, False),
])
def test_antigen_matches_formula(called, formula, expected):
    assert antigen_matches_formula(called, formula) is expected


def _antigen_serovar(serogroup, h1, h2):
    predictor = SerovarPredictor(blast_runner=None, subspecies='enterica')
    predictor.serogroup = serogroup
    predictor.h1 = h1
    predictor.h2 = h2
    return predictor.predict_serovar_from_antigen_blast()


@pytest.mark.parametrize('serogroup,h1,h2,serovar', [
    ('B', 'e,h', 'e,n,x', 'Chester'),
    ('B', 'e,h', 'e,n,z15', 'Sandiego'),
    ('C2-C3', 'z4,z23', 'e,n,x', 'Breda'),
    ('C2-C3', 'z4,z23', 'e,n,z15', 'Chailey'),
])
def test_h2_allele_decides_between_serovars_in_one_similarity_group(serogroup, h1, h2, serovar):
    """Serovars that differ only by H2 e,n,x vs e,n,z15 are told apart by the
    H2 allele instead of being returned as a list for cgMLST to pick from."""
    assert _antigen_serovar(serogroup, h1, h2) == serovar


def test_similarity_group_still_used_when_no_exact_h2_match():
    """With no exact H2 match the widened list is returned as before."""
    serovars = 'Chester|Sandiego'
    table = pd.DataFrame({'Serovar': ['Chester', 'Sandiego'], 'H2': ['e,n,x', 'e,n,z15']})
    assert SerovarPredictor.keep_exact_h2_matches(table, serovars, 'e,n,x,z15') == serovars
    assert SerovarPredictor.keep_exact_h2_matches(table, serovars, 'e,n,x') == 'Chester'
