"""Canonical descriptors for oral PAH drugs and six single-site substitutions."""
import json
from importlib.metadata import version

import gemmi
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams
from dimorphite_dl.protonate.detect import ProtonationSiteDetector

from primary import ROOT, fetch, table

ORAL = [
    "macitentan", "ambrisentan", "bosentan", "riociguat", "selexipag",
    "ralinepag", "sildenafil", "tadalafil", "treprostinil",
]
FRAGMENTS = ["CO", "OCCO", "C(=O)N", "C(=O)NC", "S(=O)(=O)N", "NC(=O)C"]
BACKUPS = ["CCO", "CC(=O)N", "CCS", "CC(O)", "OCC", "C(C)O"]


def alerts(mol, name):
    params = FilterCatalogParams()
    params.AddCatalog(getattr(params.FilterCatalogs, name))
    return [hit.GetDescription() for hit in FilterCatalog(params).GetMatches(mol)]


def descriptors(name, smiles, source, **fields):
    raw = Chem.MolFromSmiles(smiles)
    if raw is None or len(Chem.GetMolFrags(raw)) != 1:
        raise ValueError(f"{name} SMILES is empty or disconnected")
    mol = Chem.MolFromSmiles(Chem.MolToSmiles(raw))
    canon = Chem.MolToSmiles(mol)
    hydrogenated = Chem.AddHs(mol)
    charge = Chem.GetFormalCharge(mol)
    seen = set()
    sites = []
    for site in ProtonationSiteDetector()._detect_all_sites_in_molecule(hydrogenated):
        for pka in site.pkas:
            idx = site.idxs_match[pka.idx_site]
            if idx in seen:
                continue
            seen.add(idx)
            atom = mol.GetAtomWithIdx(idx)
            basic = atom.GetSymbol() == "N" and "*" not in site.name
            shift = (7.4 - pka.mean) if basic else (pka.mean - 7.4)
            fraction = 1 / (1 + 10 ** np.clip(shift, -300, 300))
            charge += (fraction if basic else -fraction) - atom.GetFormalCharge()
            sites.append({
                "atom": idx, "element": atom.GetSymbol(), "rule": site.name,
                "kind": "base" if basic else "acid", "class_mean_pKa": pka.mean,
                "fraction_ionized": fraction,
            })
    centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
    pains, brenk = [alerts(mol, key) for key in ("PAINS", "BRENK")]
    return {
        "compound": name, "source": source, "smiles": canon,
        "MW": Descriptors.MolWt(mol), "cLogP": Crippen.MolLogP(mol),
        "TPSA": rdMolDescriptors.CalcTPSA(mol), "HBD": Lipinski.NumHDonors(mol),
        "HBA": Lipinski.NumHAcceptors(mol), "rotatable_bonds": Lipinski.NumRotatableBonds(mol),
        "fraction_sp3": rdMolDescriptors.CalcFractionCSP3(mol),
        "PAINS": len(pains), "Brenk": len(brenk), "alert_names": " | ".join(pains + brenk),
        "stereocenters": json.dumps(centers), "independent_sites": json.dumps(sites),
        "ionization_version": version("dimorphite-dl"), "mean_charge_pH74": charge,
        "lipinski_mw_over_500": bool(Descriptors.MolWt(mol) > 500),
        **fields,
    }


def template(ccd, anchor, hydrogen):
    block = gemmi.cif.read(str(fetch(
        f"https://files.rcsb.org/ligands/download/{ccd}.cif", f"structures/{ccd}.cif"
    ))).sole_block()
    atoms = table(block, "_chem_comp_atom.")
    bonds = table(block, "_chem_comp_bond.")
    names = [atom["atom_id"] for atom in atoms]
    if not any({row["atom_id_1"], row["atom_id_2"]} == {anchor, hydrogen} for row in bonds):
        raise ValueError(f"{ccd} has no bond {anchor}-{hydrogen}")
    mol = Chem.RWMol()
    conf = Chem.Conformer(len(names))
    for i, atom in enumerate(atoms):
        rd_atom = Chem.Atom(atom["type_symbol"].capitalize())
        rd_atom.SetFormalCharge(int(atom["charge"]))
        rd_atom.SetProp("ccd_atom", atom["atom_id"])
        mol.AddAtom(rd_atom)
        conf.SetAtomPosition(i, [float(atom["pdbx_model_Cartn_" + axis + "_ideal"]) for axis in "xyz"])
    order = {"SING": Chem.BondType.SINGLE, "DOUB": Chem.BondType.DOUBLE, "TRIP": Chem.BondType.TRIPLE}
    for bond in bonds:
        mol.AddBond(names.index(bond["atom_id_1"]), names.index(bond["atom_id_2"]), order[bond["value_order"]])
    mol.AddConformer(conf)
    built = mol.GetMol()
    Chem.SanitizeMol(built)
    Chem.AssignAtomChiralTagsFromStructure(built)
    for i, atom in enumerate(atoms):
        if atom["pdbx_stereo_config"] not in ("R", "S"):
            built.GetAtomWithIdx(i).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    built = Chem.RemoveHs(built)
    anchor_idx = next(atom.GetIdx() for atom in built.GetAtoms() if atom.GetProp("ccd_atom") == anchor)
    return built, anchor_idx


def substitute(parent, anchor_idx, fragment):
    added = Chem.MolFromSmiles(fragment)
    if added is None:
        raise ValueError(fragment)
    edited = Chem.RWMol(Chem.CombineMols(parent, added))
    edited.AddBond(anchor_idx, parent.GetNumAtoms(), Chem.BondType.SINGLE)
    Chem.SanitizeMol(edited)
    return Chem.MolToSmiles(edited)


def main():
    rows = []
    for name in ORAL:
        url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{name}/property/IsomericSMILES,SMILES/JSON"
        payload = json.loads(fetch(url, f"chemistry/{name}.json").read_text())
        prop = payload["PropertyTable"]["Properties"][0]
        smiles = prop.get("IsomericSMILES") or prop["SMILES"]
        rows.append(descriptors(
            name, smiles, f"https://pubchem.ncbi.nlm.nih.gov/compound/{prop['CID']}",
            category="Approved or phase 3 oral drug", pdb="",
        ))
    for comp_id, pdb_id in (("GVD", "3SOC"), ("TAK", "3Q4T")):
        comp = json.loads(fetch(f"https://data.rcsb.org/rest/v1/core/chemcomp/{comp_id}", f"structures/{comp_id}.json").read_text())
        parent_smiles = comp["rcsb_chem_comp_descriptor"].get("SMILES_stereo") or comp["rcsb_chem_comp_descriptor"]["SMILES"]
        rows.append(descriptors(comp_id, parent_smiles, f"https://data.rcsb.org/rest/v1/core/chemcomp/{comp_id}", category="Co-crystallized ligand", pdb=pdb_id))
    rays = pd.read_csv(ROOT / "acvr2a_pdb_atom_sasa.csv")
    rays = rays[(rays.record == "ray") & (rays.pdb == "3Q4T") & (rays.pass_clear == True) & (rays.bound_sasa_160 > 0)]
    rays = rays.sort_values("minimum_clearance_A", ascending=False)
    if rays.empty:
        raise ValueError("No passing 3Q4T ray")
    parent_mol = anchor = host = chosen = None
    for _, candidate in rays.iterrows():
        trial, trial_anchor = template("TAK", str(candidate.atom), str(candidate.hydrogen))
        if trial.GetAtomWithIdx(trial_anchor).GetTotalNumHs() < 1:
            continue
        built = []
        for fragment in FRAGMENTS:
            product = substitute(trial, trial_anchor, fragment)
            row = descriptors(
                f"ACVR2A-OPT-{len(built) + 1}", product,
                "Single C-H substitution of TAK at " + str(candidate.atom),
                category="Computational substitution", pdb="3Q4T",
                parent_atom=str(candidate.atom), parent_hydrogen=str(candidate.hydrogen),
                parent_min_clearance_A=float(candidate.minimum_clearance_A),
                fragment=fragment,
            )
            if row["PAINS"] or row["Brenk"] or "?" in row["stereocenters"]:
                built = []
                break
            mol = Chem.MolFromSmiles(row["smiles"])
            if not mol.HasSubstructMatch(trial, useChirality=True):
                built = []
                break
            built.append(row)
        if len(built) == 6:
            parent_mol, anchor, host, chosen = trial, trial_anchor, candidate, built
            break
    if chosen is None:
        raise ValueError("No 3Q4T ray produced six stereodefined substitutions with zero PAINS and zero Brenk")
    parent_row = next(row for row in rows if row["compound"] == "TAK")
    if Chem.MolToSmiles(parent_mol) != parent_row["smiles"]:
        parent_row = descriptors(
            "TAK", Chem.MolToSmiles(parent_mol), parent_row["source"],
            category="Co-crystallized ligand", pdb="3Q4T",
            parent_atom=str(host.atom), parent_hydrogen=str(host.hydrogen),
        )
        rows = [row if row["compound"] != "TAK" else parent_row for row in rows]
    rows.extend(chosen)
    out = pd.DataFrame(rows)
    if out.smiles.duplicated().any():
        raise ValueError("Canonical SMILES are not unique")
    out.to_csv(ROOT / "acvr2a_compound_candidates.csv", index=False)
    print(out[["compound", "MW", "cLogP", "HBD", "HBA", "PAINS", "Brenk", "lipinski_mw_over_500"]].to_string(index=False))


if __name__ == "__main__":
    main()
