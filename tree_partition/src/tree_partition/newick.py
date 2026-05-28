from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path


@dataclass
class NewickNode:
    name: str = ""
    length: str = ""
    children: list["NewickNode"] = field(default_factory=list)

    def is_leaf(self) -> bool:
        return not self.children


def parse_newick_file(path: str | Path) -> NewickNode:
    text = Path(path).read_text().strip()
    if not text:
        raise ValueError(f"Empty Newick file: {path}")
    return parse_newick(text)


def parse_newick(text: str) -> NewickNode:
    index = 0

    def parse_node() -> NewickNode:
        nonlocal index
        children: list[NewickNode] = []
        name = ""
        length = ""

        if index < len(text) and text[index] == "(":
            index += 1
            while True:
                children.append(parse_node())
                if index >= len(text):
                    raise ValueError("Unexpected end of Newick while parsing children")
                if text[index] == ",":
                    index += 1
                    continue
                if text[index] == ")":
                    index += 1
                    break
                raise ValueError(f"Unexpected character in Newick: {text[index]!r}")

        while index < len(text) and text[index] not in ",():;":
            name += text[index]
            index += 1

        if index < len(text) and text[index] == ":":
            index += 1
            while index < len(text) and text[index] not in ",();":
                length += text[index]
                index += 1

        return NewickNode(name=name, length=length, children=children)

    root = parse_node()
    while index < len(text) and text[index].isspace():
        index += 1
    if index < len(text) and text[index] == ";":
        index += 1
    if text[index:].strip():
        raise ValueError(f"Unexpected trailing Newick text: {text[index:index + 40]!r}")
    return root


def leaf_names(node: NewickNode) -> list[str]:
    if node.is_leaf():
        return [node.name]
    names: list[str] = []
    for child in node.children:
        names.extend(leaf_names(child))
    return names


def to_newick(node: NewickNode) -> str:
    body = ""
    if node.children:
        body = "(" + ",".join(to_newick(child) for child in node.children) + ")"
    body += node.name
    if node.length:
        body += f":{node.length}"
    return body
