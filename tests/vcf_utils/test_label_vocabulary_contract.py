"""The FILTER vocabulary is the downstream model label contract.

Model repos read the FILTER column as training labels, so the six values are
frozen (see docs/ENSEMBLEVAR_OPTIMIZATION_GUIDELINES.md). These assertions make
the contract fail loudly if a module ever grows a seventh value or drifts from
another module's copy.
"""
from bin.common.vcf_config import CATEGORY_ORDER, FILTER_FIELD_VALUES
from bin.vcf_utils.classification_config import CATEGORIES, FILTER_DESCRIPTIONS

FROZEN = {"Somatic", "Germline", "Reference", "Artifact", "NoConsensus", "RNAedit"}


def test_consensus_vocabulary_is_frozen():
    assert set(CATEGORIES) == FROZEN


def test_stats_vocabulary_matches_consensus_vocabulary():
    assert set(FILTER_FIELD_VALUES) == FROZEN | {"PASS"}
    assert set(CATEGORY_ORDER) == FROZEN


def test_every_filter_value_has_a_header_description():
    assert set(FILTER_DESCRIPTIONS) == FROZEN


def test_vocabulary_lists_have_no_duplicates():
    assert len(CATEGORIES) == len(set(CATEGORIES))
    assert len(FILTER_FIELD_VALUES) == len(set(FILTER_FIELD_VALUES))
    assert len(CATEGORY_ORDER) == len(set(CATEGORY_ORDER))
