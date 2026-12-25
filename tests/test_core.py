import pytest
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

from repeatunitcheck.core import _join_copies, audit_record, build_oligomer, describe_linkage, polymer_key, read_unit

# --- error catalogue ------------------------------------------------------------------
@pytest.mark.parametrize("text,graph,profile", [
    ("*C1CC*", "syntax_error", "ok"),
    ("*C(F)(F)(F)(F)C*", "chemistry_error", "ok"),
    ("*CC", "ok", "wrong_star_count"),
    ("*CC(*)*", "ok", "wrong_star_count"),
    ("C[*]C[*]", "ok", "nonterminal_star"),
    ("*CC.C*", "ok", "disconnected"),
    ("[*:1]CC[*:1]", "ok", "label_conflict"),
    ("[*:1]CC*", "ok", "mixed_labels"),
    ("*=CC*", "ok", "star_bond_mismatch"),
    ("*=CC=*", "ok", "ok"),
    ("", "empty", "ok"),
    ("{[][<]CC[>][]}", "unsupported_format", "ok"),
    ("*c1cc(*)cs1", "ok", "ok"),
])
def test_error_catalog(text, graph, profile):
    u = read_unit(text)
    assert (u.graph_status, u.profile_status) == (graph, profile)


def test_soft_flags():
    assert "stereo" in read_unit("*C[C@H](F)*").flags
    assert "charged" in read_unit("*CC[N+](C)(C)C*").flags
    assert "extra_fragment" in read_unit("*CC*.[Cl-]").flags
    assert "same_anchor" in read_unit("*C*").flags


# --- oligomer building ---------------------------------------------------------------------
@pytest.mark.parametrize("text,heavy", [
    ("[*:1]c1ccc([*:2])s1", 5), ("[*:1]c1cc([*:2])cs1", 5), ("*C*", 1), ("*CC(C)(C(=O)OC)*", 7),
    ("*c1ccc(*)[nH]1", 5), ("*CC*.[Cl-]", 2), ("*Oc1ccc(C(C)(C)c2ccc(OC(=O)*)cc2)cc1", 19),
])
@pytest.mark.parametrize("n", [2, 3, 5])
def test_oligomer_graph(text, heavy, n):
    mol, joins = build_oligomer(read_unit(text), n)
    assert mol.GetNumHeavyAtoms() == n * heavy and len(joins) == n - 1


def test_thiophene_matches_demo():
    for text in ("[*:1]c1ccc([*:2])s1", "[*:1]c1cc([*:2])cs1"):
        mol, _ = build_oligomer(read_unit(text), 3)
        assert rdMolDescriptors.CalcMolFormula(mol) == "C12H8S3"
    t25 = Chem.MolToSmiles(build_oligomer(read_unit("[*:1]c1ccc([*:2])s1"), 3)[0])
    assert t25 == Chem.CanonSmiles("c1csc(-c2ccc(-c3cccs3)s2)c1")  # terthiophene drawn by hand


def test_bracket_anchor_keeps_valence():
    mol, _ = build_oligomer(read_unit("*c1ccc(*)[nH]1"), 2)
    assert rdMolDescriptors.CalcMolFormula(mol) == "C8H8N2"  # 2,2'-bipyrrole


# --- polymer key --------------------------------------------------------------------
def key(s):
    return polymer_key(read_unit(s))


def test_cyclic_shift_equivalence():
    assert key("*CCO*")[0] == key("*COC*")[0] == key("*OCC*")[0]


def test_direction_and_labels_irrelevant():
    assert key("[*:1]c1ccc([*:2])s1")[0] == key("[*:2]c1ccc([*:1])s1")[0] == key("*c1ccc(*)s1")[0]


def test_multiplicity():
    k1, m1 = key("*C*")
    k2, m2 = key("*CC*")
    k4, m4 = key("*CCCC*")
    assert k1 == k2 == k4 and (m1, m2, m4) == (1, 2, 4)
    assert key("*CCOCCO*") == (key("*CCO*")[0], 2)
    assert key("*c1ccc(-c2ccc(*)s2)s1") == (key("*c1ccc(*)s1")[0], 2)


@pytest.mark.parametrize("single,doubled", [
    ("*C=C*", "*=CC=CC=*"),
    ("*C=Cc1ccc(*)cc1", "*=Cc1ccc(C=Cc2ccc(C=*)cc2)cc1"),
    ("*C#Cc1ccc(*)cc1", "*#Cc1ccc(C#Cc2ccc(C#*)cc2)cc1"),
])
def test_multiplicity_with_multiple_bond_cut(single, doubled):
    assert key(doubled) == (key(single)[0], 2)


@pytest.mark.parametrize("plain,explicit", [
    ("*CC*", "*C([H])([H])C*"),
    ("*Nc1ccc(*)cc1", "*N([H])c1ccc(*)cc1"),
    ("*CC(*)c1ccccc1", "*CC([H])(*)c1ccccc1"),
    ("*C(=N)C*", "*C(=N/[H])/C*"),
    ("*CC(CC=N)*", "*CC(C/C=N/[H])*"),
    ("*CC(CC=N)*", "*CC(C/C=N\\[H])*"),
])
def test_explicit_hydrogens_do_not_change_the_key(plain, explicit):
    assert key(plain) == key(explicit)


@pytest.mark.parametrize("plain,labelled,rewritten", [
    ("*CC(*)c1ccccc1", "*CC([2H])(*)c1ccccc1", "*C([2H])(c1ccccc1)C*"),
    ("*CCO*", "*[13CH2]CO*", "*CO[13CH2]*"),
    ("*C=CC*", "*/C=C/C([2H])*", "*C([2H])C=C*"),
])
def test_isotopologues_stay_distinct(plain, labelled, rewritten):
    assert key(labelled)[0] == key(rewritten)[0] != key(plain)[0]


@pytest.mark.parametrize("bad", ["*CC", "*C1CC*", ""])
def test_key_of_invalid_unit_raises_clear_error(bad):
    with pytest.raises(ValueError, match="No polymer key"):
        key(bad)


def test_distinct_polymers_stay_distinct():
    assert key("*c1ccc(*)s1")[0] != key("*c1cc(*)cs1")[0]
    assert key("*CCO*")[0] != key("*CCCO*")[0]
    assert key("*CC(C)*")[0] != key("*C(C)C(C)*")[0]
    # P3HT: a regular HT single unit and an HH-TT dimer unit are different polymers
    ht = key("*c1sc(*)cc1CCCCCC")[0]
    hhtt = key("*c1sc(-c2sc(*)cc2CCCCCC)c(CCCCCC)c1")[0]
    assert ht != hhtt


def test_p3ht_written_both_ways_is_same():
    assert key("*c1sc(*)cc1CCCCCC")[0] == key("*c1cc(CCCCCC)c(*)s1")[0]


def test_reversed_unit_with_fused_heteroaromatics_is_same():
    # PolyMetriX row whose canonical column reads the chain the other way. The key ring must not
    # be perceived as aromatic, or the two writings get different keys on some RDKit versions.
    raw = "*c1cccc(-n2nc(-c3ccccc3)c3cc(Oc4ccc5c(-c6ccccc6)nn(*)c(=O)c5c4)ccc3c2=O)c1C#N"
    canon = "[*]c1cccc(-n2nc(-c3ccccc3)c3ccc(Oc4ccc5c(=O)n([*])nc(-c6ccccc6)c5c4)cc3c2=O)c1C#N"
    assert key(raw) == key(canon)


@pytest.mark.parametrize("text", ["*c1ccc(*)[nH]1", "*c1cccc(-c2nc3cc(-c4ccc5[nH]c(*)nc5c4)ccc3[nH]2)c1",
                                  "*/C=C/c1cc(OC)c(*)cc1OC"])
def test_key_keeps_hydrogens_and_parses(text):
    u = read_unit(text)
    k = key(text)[0]
    ring = Chem.MolFromSmiles(k)
    assert ring is not None
    mol, _ = _join_copies(u, 3, cyclic=True)
    assert rdMolDescriptors.CalcMolFormula(ring) == rdMolDescriptors.CalcMolFormula(mol)


# --- linkage description --------------------------------------------------------------------
@pytest.mark.parametrize("text,rel,review", [
    ("*c1ccc(*)s1", "2,5-S5", []),
    ("*c1cc(*)cs1", "2,4-S5", ["beta_linked_5ring"]),
    ("*c1ccc(*)cc1", "para", []),
    ("*c1cccc(*)c1", "meta", ["meta_linked_6ring"]),
    ("*c1ccccc1*", "ortho", ["ortho_linked_6ring"]),
    ("*c1ccc(*)nc1", "2,5-N6", []),
    ("*n1cccc1*", "1,2-N5", ["anchor_on_aromatic_heteroatom"]),
])
def test_linkage(text, rel, review):
    info = describe_linkage(read_unit(text))
    assert info["ring_relation"] == rel
    assert info["review"] == review


def test_audit_record_row():
    row = audit_record("*CC*")
    assert row["multiplicity"] == 2 and "nonprimitive_x2" in row["flags"]
    bad = audit_record("*C1CC*")
    assert bad["graph_status"] == "syntax_error" and bad["polymer_key"] == ""


def test_cut_through_triple_bond_is_same_polymer():
    # PolyMetriX's canonical column moves the cut onto a triple bond; the polymer must stay the same
    single = read_unit("*C#Cc1cccc(C#C[SiH2]*)c1")
    triple = read_unit("[*]#C[SiH2]C#Cc1cccc(C#[*])c1")
    assert triple.ok and "star_bond_triple" in triple.flags
    assert polymer_key(single)[0] == polymer_key(triple)[0]
    with pytest.raises(ValueError):
        build_oligomer(triple, 2)
    # polyacetylene: the =CH-CH= cut and the -CH=CH- cut
    assert polymer_key(read_unit("*=CC=*"))[0] == polymer_key(read_unit("*C=C*"))[0]
