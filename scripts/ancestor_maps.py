"""Move one validated pilot map to ancestor matching, leaving sample defaults intact."""

import argparse
import json
import tomllib
from pathlib import Path

import rematch


def configure(root, label):
    source = root / label
    assert (source / "validation.json").is_file()
    text = (source / "run.toml").read_text()
    before = tomllib.loads(text)
    samples = before["match"]["sources"]["rice"]
    rate = samples["recombination_rate"]
    out = root / "stages" / label / "panel"
    out.mkdir(parents=True, exist_ok=True)
    for key, name in [("output", "matched.trees"), ("workdir", "checkpoints")]:
        text = text.replace(before["match"][key], str(out / name))
    line = f"recombination_rate = {json.dumps(rate)}"
    text = text.replace(line + "\n", "")
    header = "[match.sources.ancestors]"
    text = text.replace(header, f"{header}\n{line}")
    revised = tomllib.loads(text)
    expected = before["match"]
    expected["sources"]["ancestors"]["recombination_rate"] = samples.pop(
        "recombination_rate"
    )
    expected["output"] = str(out / "matched.trees")
    expected["workdir"] = str(out / "checkpoints")
    assert revised == before
    path = out / "run.toml"
    if path.exists():
        assert path.read_text() == text
    else:
        path.write_text(text)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("label", choices=rematch.TREATMENTS[1:])
    args = parser.parse_args()
    configure(args.root.resolve(), args.label)
