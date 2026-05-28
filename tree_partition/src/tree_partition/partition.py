from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from tree_partition.newick import NewickNode, leaf_names, parse_newick_file, to_newick
from tree_partition.species import write_species_list


@dataclass
class TreeClade:
    name: str
    species: list[str]
    node: NewickNode


def partition_tree_file(
    tree_path: str | Path,
    out_dir: str | Path,
    max_species: int = 30,
    min_species: int = 15,
) -> list[TreeClade]:
    if max_species < 2:
        raise ValueError("--max-species must be at least 2")
    if min_species < 1:
        raise ValueError("--min-species must be at least 1")
    if min_species > max_species:
        raise ValueError("--min-species cannot be greater than --max-species")
    root = parse_newick_file(tree_path)
    clades = partition_tree(root, max_species=max_species, min_species=min_species)
    write_clades(clades, out_dir)
    return clades


def partition_tree(root: NewickNode, max_species: int, min_species: int) -> list[TreeClade]:
    raw_nodes = split_large_nodes(root, max_species=max_species)
    raw_nodes = merge_small_neighbors(raw_nodes, min_species=min_species, max_species=max_species)

    clades: list[TreeClade] = []
    for index, node in enumerate(sorted(raw_nodes, key=lambda item: leaf_names(item)[0]), start=1):
        species = sorted(leaf_names(node))
        clades.append(TreeClade(name=f"clade_{index:03d}", species=species, node=node))
    return clades


def split_large_nodes(root: NewickNode, max_species: int) -> list[NewickNode]:
    raw_nodes: list[NewickNode] = []

    def collect(node: NewickNode) -> None:
        count = len(leaf_names(node))
        if count <= max_species:
            raw_nodes.append(node)
            return
        if node.is_leaf():
            raw_nodes.append(node)
            return
        for child in node.children:
            collect(child)

    collect(root)
    return raw_nodes


def merge_small_neighbors(nodes: list[NewickNode], min_species: int, max_species: int) -> list[NewickNode]:
    merged: list[NewickNode] = []
    index = 0
    while index < len(nodes):
        current = nodes[index]
        current_size = len(leaf_names(current))
        if current_size >= min_species:
            merged.append(current)
            index += 1
            continue

        candidates: list[NewickNode] = [current]
        total = current_size
        index += 1
        while index < len(nodes) and total < min_species:
            next_node = nodes[index]
            next_size = len(leaf_names(next_node))
            if total + next_size > max_species:
                break
            candidates.append(next_node)
            total += next_size
            index += 1

        grouped = candidates[0] if len(candidates) == 1 else NewickNode(children=candidates)
        grouped_size = len(leaf_names(grouped))
        if grouped_size < min_species and merged:
            previous = merged[-1]
            previous_size = len(leaf_names(previous))
            if previous_size + grouped_size <= max_species:
                merged[-1] = NewickNode(children=[previous, grouped])
                continue

        merged.append(grouped)
    return absorb_small_adjacent_clades(merged, min_species=min_species, max_species=max_species)


def absorb_small_adjacent_clades(nodes: list[NewickNode], min_species: int, max_species: int) -> list[NewickNode]:
    changed = True
    while changed:
        changed = False
        for index, node in enumerate(nodes):
            node_size = len(leaf_names(node))
            if node_size >= min_species:
                continue

            choices: list[tuple[int, int]] = []
            if index > 0:
                previous_size = len(leaf_names(nodes[index - 1]))
                if previous_size + node_size <= max_species:
                    choices.append((previous_size + node_size, index - 1))
            if index + 1 < len(nodes):
                next_size = len(leaf_names(nodes[index + 1]))
                if next_size + node_size <= max_species:
                    choices.append((next_size + node_size, index + 1))
            if not choices:
                if index > 0:
                    previous_size = len(leaf_names(nodes[index - 1]))
                    choices.append((previous_size + node_size, index - 1))
                if index + 1 < len(nodes):
                    next_size = len(leaf_names(nodes[index + 1]))
                    choices.append((next_size + node_size, index + 1))
                if not choices:
                    continue

            _, neighbor_index = min(choices)
            if neighbor_index < index:
                nodes[neighbor_index] = NewickNode(children=[nodes[neighbor_index], node])
                del nodes[index]
            else:
                nodes[index] = NewickNode(children=[node, nodes[neighbor_index]])
                del nodes[neighbor_index]
            changed = True
            break
    return nodes


def write_clades(clades: list[TreeClade], out_dir: str | Path) -> None:
    root = Path(out_dir)
    root.mkdir(parents=True, exist_ok=True)
    manifest_path = root / "clades.tsv"
    with manifest_path.open("w") as manifest:
        manifest.write("clade\tn_species\tspecies\n")
        for clade in clades:
            clade_dir = root / clade.name
            clade_dir.mkdir(parents=True, exist_ok=True)
            write_species_list(clade_dir / "species.txt", clade.species)
            (clade_dir / "subtree.nwk").write_text(to_newick(clade.node) + ";\n")
            manifest.write(f"{clade.name}\t{len(clade.species)}\t{','.join(clade.species)}\n")


def read_clade_manifest(path: str | Path) -> list[TreeClade]:
    manifest = Path(path)
    clades: list[TreeClade] = []
    with manifest.open() as handle:
        header = next(handle, "").rstrip("\n").split("\t")
        expected = ["clade", "n_species", "species"]
        if header != expected:
            raise ValueError(f"Expected clade manifest header {expected}, found {header}")
        for line_number, raw_line in enumerate(handle, start=2):
            line = raw_line.rstrip("\n")
            if not line:
                continue
            fields = line.split("\t")
            if len(fields) != 3:
                raise ValueError(f"Expected 3 columns in {manifest}:{line_number}")
            species = [item for item in fields[2].split(",") if item]
            clades.append(TreeClade(name=fields[0], species=species, node=NewickNode()))
    return clades
