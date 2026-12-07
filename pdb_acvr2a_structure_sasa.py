"""Biological-assembly footprints for ACVR2A ectodomains and one kinase-inhibitor ray screen."""
from collections import defaultdict
import json

import gemmi
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist

from primary import fetch, table, ROOT

RADII = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "F": 1.47, "CL": 1.75, "BR": 1.85, "SE": 1.90, "I": 1.98}
# Mature-chain numbers Phe42, Trp60, Phe83 equal UniProt P27037 positions after the 19-residue signal.
TRIAD = {61: "F", 79: "W", 102: "F"}
STRUCTURES = {
    "39NT": {"receptor": "P27037", "partner": "nonreceptor", "mode": "receptor_footprint", "kind": "miniprotein"},
    "39NU": {"receptor": "P27037", "partner": "nonreceptor", "mode": "receptor_footprint", "kind": "miniprotein"},
    "7U5P": {"receptor": "P27037", "partner": "P08476", "mode": "receptor_footprint", "kind": "activin_a"},
    "2GOO": {"receptor": "P27038", "partner": "P12643", "mode": "receptor_footprint", "kind": "bmp2"},
    "1LX5": {"receptor": "P27038", "partner": "P18075", "mode": "receptor_footprint", "kind": "bmp7"},
    "3SOC": {"receptor": "P27037", "partner": "GVD", "mode": "ligand_burial", "kind": "kinase_inhibitor"},
    "3Q4T": {"receptor": "P27037", "partner": "TAK", "mode": "ligand_burial", "kind": "kinase_inhibitor"},
}


def sphere(n):
    k = np.arange(n)
    z = 1 - 2 * (k + 0.5) / n
    theta = k * np.pi * (3 - np.sqrt(5))
    radius = np.sqrt(np.maximum(0, 1 - z * z))
    return np.column_stack((radius * np.cos(theta), radius * np.sin(theta), z))


SPHERES = {160: sphere(160), 960: sphere(960)}


def load(pid):
    path = fetch(f"https://files.rcsb.org/download/{pid}.cif.gz", f"structures/{pid}.cif.gz")
    block = gemmi.cif.read(str(path)).sole_block()
    return block, gemmi.make_structure_from_block(block)


def meta(pid):
    data = json.loads(fetch(f"https://data.rcsb.org/rest/v1/core/entry/{pid}", f"structures/{pid}.json").read_text())
    return data


def sequence(accession):
    data = json.loads(fetch(f"https://rest.uniprot.org/uniprotkb/{accession}.json", f"uniprot/{accession}.json").read_text())
    return data["sequence"]["value"]


def residue_map(block, accession):
    mapped = {}
    for row in table(block, "_struct_ref_seq."):
        if row.get("pdbx_db_accession") != accession:
            continue
        beg, end = int(row["seq_align_beg"]), int(row["seq_align_end"])
        db, db_end = int(row["db_align_beg"]), int(row["db_align_end"])
        if db_end - db != end - beg:
            raise ValueError((accession, row))
        strand = row["pdbx_strand_id"]
        for seq in range(beg, end + 1):
            mapped[(strand, seq)] = db + (seq - beg)
    if not mapped:
        raise ValueError(f"No _struct_ref_seq rows for {accession}")
    return mapped


def entity_map(model, strand_map):
    out = {}
    for chain in model:
        for res in chain:
            uni = strand_map.get((chain.name, res.label_seq))
            if uni is not None:
                out[(res.entity_id, res.label_seq)] = uni
    if not out:
        raise ValueError("Chain mapping did not transfer onto entity sequence numbers")
    return out


def chosen_atoms(res):
    weights = defaultdict(float)
    for atom in res:
        if atom.altloc != "\x00":
            weights[atom.altloc] += atom.occ
    alt = sorted(weights, key=lambda key: (-weights[key], key))[0] if weights else ""
    picked = []
    for atom in res:
        if atom.is_hydrogen() or atom.occ <= 0:
            continue
        if atom.altloc not in ("\x00", alt):
            continue
        element = atom.element.name.upper()
        if element not in RADII:
            raise ValueError(f"No radius for element {element}")
        picked.append(atom)
    return picked


def xyz(atom):
    return np.array([atom.pos.x, atom.pos.y, atom.pos.z])


def exposed(query, query_r, env, env_r, points):
    counts = np.empty(len(query), dtype=int)
    if len(env) == 0:
        counts[:] = len(points)
        return counts
    tree = cKDTree(env)
    limit = float(env_r.max())
    for i, (point, radius) in enumerate(zip(query, query_r)):
        shell = point + points * radius
        near = tree.query_ball_point(point, radius + limit)
        if not near:
            counts[i] = len(points)
            continue
        dist = cdist(shell, env[near])
        counts[i] = int((dist >= env_r[near]).all(axis=1).sum())
    return counts


def areas(counts, radii, n_points):
    return 4 * np.pi * radii ** 2 * counts / n_points


def fit(x, y):
    u, _, vt = np.linalg.svd((x - x.mean(0)).T @ (y - y.mean(0)))
    sign = np.sign(np.linalg.det(u @ vt))
    rotation = u @ np.diag([1, 1, sign]) @ vt
    return rotation


def ray_directions(comp, names, points):
    block = gemmi.cif.read(str(fetch(
        f"https://files.rcsb.org/ligands/download/{comp}.cif", f"structures/{comp}.cif"
    ))).sole_block()
    ideal = {
        row["atom_id"]: np.array([float(row["pdbx_model_Cartn_" + axis + "_ideal"]) for axis in "xyz"])
        for row in table(block, "_chem_comp_atom.")
    }
    graph = defaultdict(set)
    for row in table(block, "_chem_comp_bond."):
        a, b = row["atom_id_1"], row["atom_id_2"]
        graph[a].add(b)
        graph[b].add(a)
    observed = dict(zip(names, points))
    out = defaultdict(list)
    for atom in names:
        neighbors = sorted(graph[atom] & observed.keys())
        frame = [atom] + neighbors
        if len(frame) < 3 and neighbors:
            frame += sorted((graph[neighbors[0]] & observed.keys()) - set(frame))
        if len(frame) < 3:
            continue
        rotation = fit(np.array([ideal[k] for k in frame]), np.array([observed[k] for k in frame]))
        for hydrogen in sorted(graph[atom]):
            if hydrogen.startswith("H") and hydrogen in ideal:
                vector = (ideal[hydrogen] - ideal[atom]) @ rotation
                out[atom].append((hydrogen, vector / np.linalg.norm(vector)))
    return out


def collect(pid, spec, asu_map):
    block, structure = load(pid)
    info = meta(pid)
    assembly = next(item for item in structure.assemblies if item.name == "1")
    model = gemmi.make_assembly(assembly, structure[0], gemmi.HowToNameCopiedChain.AddNumber)
    strand_map = residue_map(block, spec["receptor"])
    uni_of = entity_map(structure[0], strand_map)
    partner_of = {}
    if spec["mode"] == "receptor_footprint" and spec["partner"] != "nonreceptor":
        partner_of = entity_map(structure[0], residue_map(block, spec["partner"]))
    receptor_entities = {entity for (entity, _), _uni in uni_of.items()}
    receptor, partner = [], []
    for chain in model:
        for res in chain:
            atoms = chosen_atoms(res)
            if not atoms:
                continue
            uni = uni_of.get((res.entity_id, res.label_seq))
            is_receptor = res.entity_id in receptor_entities and res.entity_type == gemmi.EntityType.Polymer
            is_partner = False
            if spec["mode"] == "ligand_burial":
                is_partner = res.name == spec["partner"]
                is_receptor = res.entity_type == gemmi.EntityType.Polymer and res.entity_id in receptor_entities
            elif spec["partner"] == "nonreceptor":
                is_partner = res.entity_type == gemmi.EntityType.Polymer and res.entity_id not in receptor_entities
            else:
                is_partner = (res.entity_id, res.label_seq) in partner_of
            bucket = receptor if is_receptor else partner if is_partner else None
            if bucket is None:
                continue
            for atom in atoms:
                bucket.append({
                    "xyz": xyz(atom),
                    "element": atom.element.name.upper(),
                    "chain": chain.name,
                    "auth": str(res.seqid.num),
                    "label": res.label_seq,
                    "resname": res.name,
                    "atom": atom.name,
                    "uniprot": uni,
                    "entity": res.entity_id,
                })
    if not receptor or not partner:
        raise ValueError(f"{pid} assembly 1 did not contain both receptor and partner atoms")
    rec_xyz = np.stack([a["xyz"] for a in receptor])
    par_xyz = np.stack([a["xyz"] for a in partner])
    rec_r = np.array([RADII[a["element"]] + 1.4 for a in receptor])
    par_r = np.array([RADII[a["element"]] + 1.4 for a in partner])
    summary = {
        "pdb": pid,
        "kind": spec["kind"],
        "sasa_mode": spec["mode"],
        "title": info["struct"]["title"],
        "method": info["rcsb_entry_info"]["experimental_method"],
        "resolution_A": info["rcsb_entry_info"]["resolution_combined"][0],
        "release_date": info["rcsb_accession_info"]["initial_release_date"][:10],
        "receptor_uniprot": spec["receptor"],
        "partner": spec["partner"],
        "assembly": assembly.name,
        "assembly_description": assembly.oligomeric_details,
        "receptor_atoms": len(receptor),
        "partner_atoms": len(partner),
        "mapped_residues": len({a["uniprot"] for a in receptor if a["uniprot"]}),
    }
    atom_rows = []
    residue = {}
    if spec["mode"] == "receptor_footprint":
        both_xyz = np.vstack([rec_xyz, par_xyz])
        both_r = np.concatenate([rec_r, par_r])
        for n_points, points in SPHERES.items():
            free = np.empty(len(receptor), dtype=int)
            bound = np.empty(len(receptor), dtype=int)
            rec_tree = cKDTree(rec_xyz)
            both_tree = cKDTree(both_xyz)
            for i, atom in enumerate(receptor):
                shell = rec_xyz[i] + points * rec_r[i]
                rec_near = [j for j in rec_tree.query_ball_point(rec_xyz[i], rec_r[i] + rec_r.max()) if j != i]
                both_near = [j for j in both_tree.query_ball_point(rec_xyz[i], rec_r[i] + both_r.max()) if j != i]
                free[i] = len(points) if not rec_near else int((cdist(shell, rec_xyz[rec_near]) >= rec_r[rec_near]).all(1).sum())
                bound[i] = len(points) if not both_near else int((cdist(shell, both_xyz[both_near]) >= both_r[both_near]).all(1).sum())
            free_area = areas(free, rec_r, n_points)
            bound_area = areas(bound, rec_r, n_points)
            delta = free_area - bound_area
            summary[f"delta_sasa_{n_points}"] = float(delta.sum())
            for atom, value in zip(receptor, delta):
                atom[f"delta_sasa_{n_points}"] = float(value)
        summary["sasa_sensitivity_A2"] = summary["delta_sasa_960"] - summary["delta_sasa_160"]
        for atom in receptor:
            if atom["uniprot"] is None:
                continue
            key = (atom["chain"], atom["uniprot"], atom["resname"])
            row = residue.setdefault(key, {
                "pdb": pid, "chain": atom["chain"], "uniprot_position": atom["uniprot"],
                "resname": atom["resname"], "delta_sasa_160": 0.0, "delta_sasa_960": 0.0,
            })
            row["delta_sasa_160"] += atom["delta_sasa_160"]
            row["delta_sasa_960"] += atom["delta_sasa_960"]
            atom_rows.append({
                "record": "atom", "pdb": pid, "chain": atom["chain"], "auth_seq": atom["auth"],
                "resname": atom["resname"], "atom": atom["atom"], "element": atom["element"],
                "uniprot_position": atom["uniprot"], "delta_sasa_160": atom["delta_sasa_160"],
                "delta_sasa_960": atom["delta_sasa_960"],
            })
    else:
        for n_points, points in SPHERES.items():
            free = np.empty(len(partner), dtype=int)
            bound = np.empty(len(partner), dtype=int)
            lig_tree = cKDTree(par_xyz)
            env_xyz = np.vstack([par_xyz, rec_xyz])
            env_r = np.concatenate([par_r, rec_r])
            env_tree = cKDTree(env_xyz)
            for i in range(len(partner)):
                shell = par_xyz[i] + points * par_r[i]
                lig_near = [j for j in lig_tree.query_ball_point(par_xyz[i], par_r[i] + par_r.max()) if j != i]
                env_near = [j for j in env_tree.query_ball_point(par_xyz[i], par_r[i] + env_r.max()) if not (j == i)]
                free[i] = len(points) if not lig_near else int((cdist(shell, par_xyz[lig_near]) >= par_r[lig_near]).all(1).sum())
                bound[i] = len(points) if not env_near else int((cdist(shell, env_xyz[env_near]) >= env_r[env_near]).all(1).sum())
            free_area = areas(free, par_r, n_points)
            bound_area = areas(bound, par_r, n_points)
            summary[f"free_sasa_{n_points}"] = float(free_area.sum())
            summary[f"bound_sasa_{n_points}"] = float(bound_area.sum())
            summary[f"delta_sasa_{n_points}"] = float((free_area - bound_area).sum())
            summary[f"burial_pct_{n_points}"] = 100.0 * summary[f"delta_sasa_{n_points}"] / summary[f"free_sasa_{n_points}"]
            for atom, free_i, bound_i in zip(partner, free_area, bound_area):
                atom[f"bound_sasa_{n_points}"] = float(bound_i)
                atom[f"delta_sasa_{n_points}"] = float(free_i - bound_i)
        summary["sasa_sensitivity_A2"] = summary["delta_sasa_960"] - summary["delta_sasa_160"]
        summary["burial_pct_sensitivity"] = summary["burial_pct_960"] - summary["burial_pct_160"]
        protein_tree = cKDTree(rec_xyz)
        passed = 0
        screened = 0
        best = None
        groups = defaultdict(list)
        for index, atom in enumerate(partner):
            groups[(atom["chain"], atom["auth"])].append(index)
            atom_rows.append({
                "record": "atom", "pdb": pid, "chain": atom["chain"], "auth_seq": atom["auth"],
                "resname": atom["resname"], "atom": atom["atom"], "element": atom["element"],
                "uniprot_position": "", "delta_sasa_160": atom["delta_sasa_160"],
                "delta_sasa_960": atom["delta_sasa_960"], "bound_sasa_160": atom["bound_sasa_160"],
            })
        for indexes in groups.values():
            names = [partner[i]["atom"] for i in indexes]
            directions = ray_directions(spec["partner"], names, par_xyz[indexes])
            for index in indexes:
                atom = partner[index]
                if atom["element"] != "C":
                    continue
                for hydrogen, vector in directions.get(atom["atom"], []):
                    probes = atom["xyz"] + np.array([1.5, 3.0, 4.5])[:, None] * vector
                    clear = protein_tree.query(probes)[0]
                    screened += 1
                    ok = bool(np.min(clear) >= 2.20)
                    passed += int(ok)
                    row = {
                        "record": "ray", "pdb": pid, "chain": atom["chain"], "auth_seq": atom["auth"],
                        "resname": atom["resname"], "atom": atom["atom"], "element": atom["element"],
                        "hydrogen": hydrogen, "d15": float(clear[0]), "d30": float(clear[1]),
                        "d45": float(clear[2]), "minimum_clearance_A": float(np.min(clear)),
                        "pass_clear": ok, "bound_sasa_160": atom["bound_sasa_160"],
                    }
                    atom_rows.append(row)
                    if ok and atom["bound_sasa_160"] > 0 and (best is None or row["minimum_clearance_A"] > best["minimum_clearance_A"]):
                        best = row
        summary["rays_screened"] = screened
        summary["rays_passed"] = passed
        if best is None:
            raise ValueError(f"{pid} had no passing parent C-H ray with bound SASA")
        summary["best_ray_atom"] = best["atom"]
        summary["best_ray_hydrogen"] = best["hydrogen"]
        summary["best_ray_clearance_A"] = best["minimum_clearance_A"]
        summary["best_ray_bound_sasa_160"] = best["bound_sasa_160"]
    return summary, atom_rows, list(residue.values())


def check_triad(residues, accession):
    seq = sequence(accession)
    grouped = defaultdict(list)
    for row in residues:
        if row["pdb"] not in {"39NT", "39NU", "7U5P"}:
            continue
        grouped[(row["pdb"], row["uniprot_position"])].append(row)
    for pos, aa in TRIAD.items():
        if seq[pos - 1] != aa:
            raise ValueError((accession, pos, seq[pos - 1], aa))
    return grouped


def main():
    human = sequence("P27037")
    mouse = sequence("P27038")
    same = sum(a == b for a, b in zip(human, mouse))
    summaries, atoms, residues = [], [], []
    for pid, spec in STRUCTURES.items():
        print("structure", pid, flush=True)
        summary, atom_rows, residue_rows = collect(pid, spec, None)
        if spec["receptor"] == "P27037" and spec["mode"] == "receptor_footprint":
            for pos, aa in TRIAD.items():
                values = [r["delta_sasa_160"] for r in residue_rows if r["uniprot_position"] == pos]
                names = {r["resname"] for r in residue_rows if r["uniprot_position"] == pos}
                if not values:
                    raise ValueError(f"{pid} is missing UniProt {pos}")
                expected = {"F": "PHE", "W": "TRP"}[aa]
                if names != {expected}:
                    raise ValueError((pid, pos, names))
                summary[f"triad_{aa}{pos}_mean_delta_160"] = float(np.mean(values))
                summary[f"triad_{aa}{pos}_mean_delta_960"] = float(np.mean([
                    r["delta_sasa_960"] for r in residue_rows if r["uniprot_position"] == pos
                ]))
        summaries.append(summary)
        atoms.extend(atom_rows)
        residues.extend(residue_rows)
        print(" ", summary.get("delta_sasa_160"), summary.get("sasa_sensitivity_A2"), flush=True)
    pd.DataFrame(summaries).to_csv(ROOT / "acvr2a_pdb_sasa_summary.csv", index=False)
    pd.DataFrame(atoms).to_csv(ROOT / "acvr2a_pdb_atom_sasa.csv", index=False)
    residue_frame = pd.DataFrame(residues)
    if len(residue_frame):
        residue_frame["mature_position"] = residue_frame["uniprot_position"] - 19
        residue_frame["triad"] = residue_frame["uniprot_position"].isin(TRIAD)
        residue_frame["human_mouse_same_aa"] = [
            (isinstance(pos, (int, np.integer)) and pos <= len(human) and pos <= len(mouse) and human[pos - 1] == mouse[pos - 1])
            for pos in residue_frame["uniprot_position"]
        ]
    residue_frame.to_csv(ROOT / "acvr2a_pdb_pocket_residues.csv", index=False)
    print("shared identical prefix residues", same, "of", min(len(human), len(mouse)))


if __name__ == "__main__":
    main()
