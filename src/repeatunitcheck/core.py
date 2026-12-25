"""RepeatUnitCheck core.

For linear PSMILES repeat units with two attachment points:
  * parsing and attachment-point (star) checks -> graph_status, profile_status, flags
  * finite oligomer building with source-atom provenance
  * linkage description that needs no declared target (ring locants)
  * a polymer key independent of cut position, direction and unit multiplicity

Uses RDKit only. The key is the canonical SMILES of the macrocycle formed by
joining k copies head to tail, so *CCO* and *COC*, and *C* and *CC*, share a key.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

RING_KEY_COPIES = 3  # copies in the macrocycle; >= 3 so units like *C* do not create a double edge
_BIGSMILES_CHARS = re.compile(r"[{}<>$]")
_JOINABLE = (Chem.BondType.SINGLE, Chem.BondType.DOUBLE, Chem.BondType.TRIPLE)
_METALS = {3, 4, 11, 12, 13, *range(19, 32), *range(37, 51), *range(55, 85), *range(87, 104)}


@dataclass
class Unit:
    """A parsed repeat unit with the results of its profile checks."""

    text: str
    mol: Chem.Mol | None = None
    graph_status: str = "ok"          # ok | empty | unsupported_format | syntax_error | chemistry_error
    profile_status: str = "ok"        # ok | wrong_star_count | nonterminal_star | ... (see below)
    message: str = ""
    flags: list[str] = field(default_factory=list)
    a_star: int = -1
    b_star: int = -1
    a_anchor: int = -1
    b_anchor: int = -1
    assignment: str = ""             # labelled | text_order
    star_bond: Chem.BondType = Chem.BondType.SINGLE

    @property
    def ok(self) -> bool:
        return self.graph_status == "ok" and self.profile_status == "ok"


# --------------------------------------------------------------------------- parsing
def read_unit(text: str) -> Unit:
    u = Unit(text=text)
    s = (text or "").strip()
    if not s:
        u.graph_status, u.message = "empty", "Empty input."
        return u
    if _BIGSMILES_CHARS.search(s):
        u.graph_status, u.message = "unsupported_format", "Contains BigSMILES/stochastic syntax."
        return u
    raw = Chem.MolFromSmiles(s, sanitize=False)
    if raw is None:
        u.graph_status, u.message = "syntax_error", "SMILES could not be parsed (e.g. an unclosed ring)."
        return u
    mol = Chem.Mol(raw)
    try:
        Chem.SanitizeMol(mol)
        if any(a.GetAtomicNum() == 1 for a in mol.GetAtoms()):
            params = Chem.RemoveHsParameters()  # [H] written as an atom must not change the unit
            params.removeDefiningBondStereo = True
            mol = Chem.RemoveHs(mol, params)
    except Exception as exc:  # valence, aromaticity that cannot be kekulized, etc.
        u.graph_status, u.message = "chemistry_error", str(exc).splitlines()[0]
        u.mol = raw
        return u
    u.mol = mol
    _check_profile(u)
    return u


def _check_profile(u: Unit) -> None:
    mol = u.mol
    stars = [a for a in mol.GetAtoms() if a.GetAtomicNum() == 0]

    def fail(status: str, msg: str) -> None:
        u.profile_status, u.message = status, msg

    if len(stars) != 2:
        return fail("wrong_star_count", f"Found {len(stars)} attachment points; the linear profile needs exactly 2.")
    for st in stars:
        if st.GetDegree() != 1:
            return fail("nonterminal_star", f"Star atom {st.GetIdx()} has {st.GetDegree()} neighbours; an end point must have exactly one.")
        nb = st.GetNeighbors()[0]
        if nb.GetAtomicNum() == 0:
            return fail("star_star_bond", "The two stars are bonded to each other.")
        if st.GetIsAromatic() or st.IsInRing():
            return fail("star_in_ring", "A star is part of a ring.")
    kinds = [st.GetBonds()[0].GetBondType() for st in stars]
    if Chem.BondType.AROMATIC in kinds or any(k not in _JOINABLE for k in kinds):
        return fail("star_bond_unsupported", f"Unsupported attachment bond type: {[k.name for k in kinds]}.")
    if kinds[0] != kinds[1]:
        return fail("star_bond_mismatch", f"The two ends have different bond types ({kinds[0].name}/{kinds[1].name}); joining would change a bond order.")
    u.star_bond = kinds[0]
    if kinds[0] != Chem.BondType.SINGLE:
        u.flags.append(f"star_bond_{kinds[0].name.lower()}")  # the cut runs through a multiple bond

    frag_of = {}
    for fi, frag in enumerate(Chem.GetMolFrags(mol)):
        for i in frag:
            frag_of[i] = fi
    if frag_of[stars[0].GetIdx()] != frag_of[stars[1].GetIdx()]:
        return fail("disconnected", "The two ends are not in the same connected component.")
    if len(set(frag_of.values())) > 1:
        u.flags.append("extra_fragment")  # e.g. a counter-ion; the key uses only the chain component

    labels = [st.GetAtomMapNum() or st.GetIsotope() for st in stars]
    if all(labels):
        if labels[0] == labels[1]:
            return fail("label_conflict", f"Both ends carry the same label ({labels[0]}).")
        stars = sorted(stars, key=lambda a: a.GetAtomMapNum() or a.GetIsotope())
        u.assignment = "labelled"
    elif any(labels):
        return fail("mixed_labels", "One end is labelled and the other is not; the A/B assignment is ambiguous.")
    else:
        u.assignment = "text_order"  # the first star in the text is A

    u.a_star, u.b_star = stars[0].GetIdx(), stars[1].GetIdx()
    u.a_anchor = stars[0].GetNeighbors()[0].GetIdx()
    u.b_anchor = stars[1].GetNeighbors()[0].GetIdx()

    # soft flags: they do not stop the check, they show up in the report
    chain = {i for i, f in frag_of.items() if f == frag_of[u.a_star]}
    atoms = [mol.GetAtomWithIdx(i) for i in chain]
    if any(a.GetFormalCharge() for a in atoms):
        u.flags.append("charged")
    if any(a.GetNumRadicalElectrons() for a in atoms):
        u.flags.append("radical")
    if any(a.GetAtomicNum() in _METALS for a in atoms):
        u.flags.append("metal")
    if Chem.FindMolChiralCenters(mol, includeUnassigned=False, useLegacyImplementation=False) or any(
        b.GetStereo() != Chem.BondStereo.STEREONONE for b in mol.GetBonds()
    ):
        u.flags.append("stereo")
    if u.a_anchor == u.b_anchor:
        u.flags.append("same_anchor")


# --------------------------------------------------------------------------- joining
def _join_copies(u: Unit, n: int, cyclic: bool) -> tuple[Chem.Mol, list[tuple[int, int]]]:
    """Join n copies with B(i) -> A(i+1) bonds of the attachment bond type.

    cyclic=False: the outer ends are capped with H. cyclic=True: the last copy is bonded to the first.
    Every atom carries `copy` and `src` properties. Returned bonds are (left, right) atom indices.
    """
    assert u.ok, "A unit that failed the profile checks cannot be joined."
    if not cyclic and u.star_bond != Chem.BondType.SINGLE:
        raise ValueError("H-capping is undefined for multiple attachment bonds; only the ring key can be built.")
    frag_atoms = next(f for f in Chem.GetMolFrags(u.mol) if u.a_star in f)
    unit = Chem.RWMol(u.mol)
    for i in sorted(set(range(unit.GetNumAtoms())) - set(frag_atoms), reverse=True):
        unit.RemoveAtom(i)  # counter-ions etc. are not part of the chain
    keep = sorted(frag_atoms)
    remap = {old: new for new, old in enumerate(keep)}
    a_star, b_star, a_anc, b_anc = (remap[x] for x in (u.a_star, u.b_star, u.a_anchor, u.b_anchor))
    for at in unit.GetAtoms():
        at.SetIntProp("src", keep[at.GetIdx()])
        at.SetAtomMapNum(0)
        if at.GetAtomicNum() == 0:
            at.SetIsotope(0)
    base = unit.GetMol()
    size = base.GetNumAtoms()

    combo = base
    for _ in range(1, n):
        combo = Chem.CombineMols(combo, base)
    rw = Chem.RWMol(combo)
    for at in rw.GetAtoms():
        at.SetIntProp("copy", at.GetIdx() // size)

    links = range(n) if cyclic else range(n - 1)
    joins, drop = [], []
    for i in links:
        j = (i + 1) % n
        left, right = i * size + b_anc, j * size + a_anc
        if rw.GetBondBetweenAtoms(left, right) is not None:
            raise ValueError("An inter-copy bond already exists (macrocycle too small).")
        rw.AddBond(left, right, u.star_bond)
        joins.append((left, right))
        drop += [i * size + b_star, j * size + a_star]
    if not cyclic:  # turn the outer ends into H
        for idx in (a_star, (n - 1) * size + b_star):
            rw.GetAtomWithIdx(idx).SetAtomicNum(1)
    for idx in sorted(drop, reverse=True):
        rw.RemoveAtom(idx)
        joins = [(x - (x > idx), y - (y > idx)) for x, y in joins]
    mol = rw.GetMol()
    Chem.SanitizeMol(mol)
    if not cyclic:
        # make the H caps implicit; RemoveHs can shift indices, so rebuild the
        # bond list from (copy, source atom) pairs
        pairs = [((mol.GetAtomWithIdx(x).GetIntProp("copy"), mol.GetAtomWithIdx(x).GetIntProp("src")),
                  (mol.GetAtomWithIdx(y).GetIntProp("copy"), mol.GetAtomWithIdx(y).GetIntProp("src"))) for x, y in joins]
        mol = Chem.RemoveHs(mol)
        key = {(a.GetIntProp("copy"), a.GetIntProp("src")): a.GetIdx() for a in mol.GetAtoms()}
        joins = [(key[p], key[q]) for p, q in pairs]
    return mol, joins


def build_oligomer(u: Unit, n: int = 3) -> tuple[Chem.Mol, list[tuple[int, int]]]:
    """H-capped n-mer and its list of inter-copy bonds. Runs physical graph checks."""
    mol, joins = _join_copies(u, n, cyclic=False)
    heavy = sum(1 for a in u.mol.GetAtoms() if a.GetAtomicNum() > 1 and a.GetIdx() in
                next(f for f in Chem.GetMolFrags(u.mol) if u.a_star in f))
    assert len(Chem.GetMolFrags(mol)) == 1
    assert mol.GetNumHeavyAtoms() == n * heavy
    assert len(joins) == n - 1
    for x, y in joins:
        bond = mol.GetBondBetweenAtoms(x, y)
        assert bond.GetBondType() == Chem.BondType.SINGLE
        assert mol.GetAtomWithIdx(y).GetIntProp("copy") == mol.GetAtomWithIdx(x).GetIntProp("copy") + 1
    return mol, joins


def _ring_smiles(u: Unit, k: int) -> str:
    mol, _ = _join_copies(u, k, cyclic=True)
    for a in mol.GetAtoms():
        a.ClearProp("src"), a.ClearProp("copy")
    # Perceive aromaticity in 5- and 6-membered rings only. With the default model, some
    # RDKit versions mark the large key ring itself aromatic, depending on the input atom order.
    # H counts are fixed first so that e.g. pyrrole N-H survives the re-perception.
    Chem.Kekulize(mol, clearAromaticFlags=True)
    for a in mol.GetAtoms():
        a.SetNumExplicitHs(a.GetTotalNumHs())
        a.SetNoImplicit(True)
    Chem.SanitizeMol(mol, Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_SETAROMATICITY)
    Chem.SetAromaticity(mol, Chem.AromaticityModel.AROMATICITY_SIMPLE)
    # stereo is not part of the key, but isotopes are: a deuterated polymer is a different one
    isotopes = any(a.GetIsotope() for a in mol.GetAtoms())
    if isotopes:
        Chem.RemoveStereochemistry(mol)
    return Chem.MolToSmiles(mol, isomericSmiles=isotopes)


# --------------------------------------------------------------------------- unit multiplicity
def _heavy_in_chain(u: Unit) -> int:
    frag = next(f for f in Chem.GetMolFrags(u.mol) if u.a_star in f)
    return sum(1 for i in frag if u.mol.GetAtomWithIdx(i).GetAtomicNum() > 1)


def primitive(u: Unit) -> tuple[Unit, int]:
    """If the unit is m copies of a smaller unit (e.g. *CC* = (*C*)x2), return that smaller unit and m."""
    size = _heavy_in_chain(u)
    path = Chem.GetShortestPath(u.mol, u.a_anchor, u.b_anchor) if u.a_anchor != u.b_anchor else ()
    target = None
    for x, y in zip(path, path[1:]):
        bond = u.mol.GetBondBetweenAtoms(x, y)
        # in a repeated unit, the inner joints have the same bond type as the attachment bonds
        if bond.IsInRing() or bond.GetBondType() != u.star_bond:
            continue
        frags = Chem.FragmentOnBonds(u.mol, [bond.GetIdx()], addDummies=True, bondTypes=[u.star_bond])
        for f in Chem.GetMolFrags(frags, asMols=True, sanitizeFrags=False):
            heavy = sum(1 for a in f.GetAtoms() if a.GetAtomicNum() > 1)
            if heavy == 0 or size % heavy or heavy == size:
                continue
            stars = [a for a in f.GetAtoms() if a.GetAtomicNum() == 0]
            if len(stars) != 2:
                continue
            for a in stars:
                a.SetIsotope(0), a.SetAtomMapNum(0)
            cand = read_unit(Chem.MolToSmiles(f))
            if not cand.ok:
                continue
            m = size // heavy
            if target is None:
                target = _ring_smiles(u, RING_KEY_COPIES)
            try:
                if _ring_smiles(cand, RING_KEY_COPIES * m) == target:
                    smaller, m2 = primitive(cand)
                    return smaller, m * m2
            except ValueError:
                continue
    return u, 1


def polymer_key(u: Unit) -> tuple[str, int]:
    """Key independent of cut position, direction and multiplicity, plus the multiplicity."""
    if not u.ok:
        raise ValueError(f"No polymer key for {u.text!r}: {u.message}")
    prim, m = primitive(u)
    return _ring_smiles(prim, RING_KEY_COPIES), m


def exact_key(u: Unit) -> str:
    """Canonical PSMILES as written (cut included), with labels removed."""
    m = Chem.Mol(u.mol)
    for a in m.GetAtoms():
        if a.GetAtomicNum() == 0:
            a.SetAtomMapNum(0), a.SetIsotope(0)
    return Chem.MolToSmiles(m)


# --------------------------------------------------------------------------- linkage description
def _ring_locants(mol: Chem.Mol, ring: tuple[int, ...], a: int, b: int) -> str | None:
    n = len(ring)
    het = [i for i in ring if mol.GetAtomWithIdx(i).GetAtomicNum() != 6]
    if n not in (5, 6) or len(het) > 1:
        return None
    start = ring.index(het[0]) if het else ring.index(a)
    best = None
    for direction in (1, -1):
        pos = {ring[(start + direction * k) % n]: k + 1 for k in range(n)}
        loc = tuple(sorted((pos[a], pos[b])))
        best = loc if best is None or loc < best else best
    if not het:  # carbocycle: locant 1 goes to the first end
        d = best[1] - best[0]
        return {6: {1: "ortho", 2: "meta", 3: "para"}, 5: {1: "1,2", 2: "1,3"}}[n].get(d, "?")
    sym = mol.GetAtomWithIdx(het[0]).GetSymbol()
    return f"{best[0]},{best[1]}-{sym}{n}"


def describe_linkage(u: Unit) -> dict:
    """Describe the linkage without a declared target; flag cases that need review."""
    mol, a, b = u.mol, u.a_anchor, u.b_anchor
    info: dict = {"backbone_bonds": 0, "ring_relation": "", "review": []}
    if a == b:
        info["ring_relation"] = "same_atom"
        return info
    path = Chem.GetShortestPath(mol, a, b)
    info["backbone_bonds"] = len(path) - 1
    info["conjugated_backbone"] = all(
        mol.GetBondBetweenAtoms(x, y).GetIsConjugated() for x, y in zip(path, path[1:])
    )
    rings = mol.GetRingInfo().AtomRings()
    shared = [r for r in rings if a in r and b in r]
    if shared:
        ring = min(shared, key=len)
        rel = _ring_locants(mol, ring, a, b)
        info["ring_relation"] = rel or f"ring{len(ring)}"
        aromatic = all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring)
        het_anchor = any(mol.GetAtomWithIdx(x).GetAtomicNum() != 6 for x in (a, b))
        d = min(abs(ring.index(a) - ring.index(b)), len(ring) - abs(ring.index(a) - ring.index(b)))
        if aromatic and len(ring) == 5 and rel and "-" in rel and not het_anchor and not rel.startswith("2,5"):
            info["review"].append("beta_linked_5ring")      # e.g. 2,4- or 3,4-thiophene
        if aromatic and len(ring) == 6 and d in (1, 2):
            info["review"].append("ortho_linked_6ring" if d == 1 else "meta_linked_6ring")
    elif any(a in r for r in rings) and any(b in r for r in rings):
        info["ring_relation"] = "different_rings"
    for anc in (a, b):
        at = mol.GetAtomWithIdx(anc)
        if at.GetIsAromatic() and at.GetAtomicNum() != 6:
            info["review"].append("anchor_on_aromatic_heteroatom")
    # substituent next to an end on a 5-membered heteroaromatic: a single unit is always head-to-tail
    for r in shared:
        if len(r) == 5:
            subs = [i for i in r if i not in (a, b) and any(
                nb.GetIdx() not in r and nb.GetAtomicNum() > 1 for nb in mol.GetAtomWithIdx(i).GetNeighbors())]
            near = sorted({"A" if mol.GetBondBetweenAtoms(i, a) else "B" for i in subs
                           if mol.GetBondBetweenAtoms(i, a) or mol.GetBondBetweenAtoms(i, b)})
            if near == ["A"] or near == ["B"]:
                info["review"].append("single_unit_implies_head_to_tail")
    return info


# --------------------------------------------------------------------------- one-call audit
def audit_record(text: str) -> dict:
    u = read_unit(text)
    row = {
        "input": text, "graph_status": u.graph_status, "profile_status": u.profile_status,
        "message": u.message, "flags": list(u.flags), "assignment": u.assignment,
        "exact_key": "", "polymer_key": "", "multiplicity": "", "ring_relation": "",
        "backbone_bonds": "", "conjugated_backbone": "", "review": [],
    }
    if not u.ok:
        return row
    row["exact_key"] = exact_key(u)
    try:
        row["polymer_key"], row["multiplicity"] = polymer_key(u)
        if row["multiplicity"] > 1:
            row["flags"].append(f"nonprimitive_x{row['multiplicity']}")
    except Exception as exc:  # if the key cannot be built, the row is still reported
        row["flags"].append("key_failed")
        row["message"] = f"Key could not be built: {exc}"
    lk = describe_linkage(u)
    row.update(ring_relation=lk["ring_relation"], backbone_bonds=lk["backbone_bonds"],
               conjugated_backbone=lk.get("conjugated_backbone", ""), review=lk["review"])
    return row
