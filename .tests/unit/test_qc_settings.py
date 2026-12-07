"""Unit tests of the diagnostics settings (params.qc): no data needed.

They read what the checkout holds, so they pass unchanged whatever settings it defines:
  - QC_DEFAULTS in workflow/rules/qc.smk and the schema workflow/schemas/qc.json name the same keys;
  - every block of the schema refuses a key it does not list;
  - the defaults pass the schema, and an unknown, old or misplaced key fails it;
  - the commented params.qc block of each config template gives exactly QC_DEFAULTS;
  - the params.qc block of each test config passes the schema;
  - qc_merge_settings() gives the defaults for an absent or empty block, and keeps the defaults of
    the keys a block given in part leaves out;
  - qc.json is written as json.dumps(indent=2, ensure_ascii=False) writes it, with a final newline.

The schema is checked with jsonschema when it is installed, and always with a small validator of
the keywords qc.json uses; where both run they must agree. The YAML blocks are read with a small
reader of block mappings and flow lists, checked against PyYAML when it is installed.

Run: python .tests/unit/test_qc_settings.py
"""

import ast
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
QC_SMK = ROOT / "workflow" / "rules" / "qc.smk"
SCHEMA = ROOT / "workflow" / "schemas" / "qc.json"
TEMPLATES = sorted((ROOT / "config" / "templates").glob("*/config.yaml"))
TEST_CONFIGS = sorted((ROOT / "config" / "tests").glob("*/config.yaml"))

try:
    import jsonschema
except ImportError:
    jsonschema = None
try:
    import yaml
except ImportError:
    yaml = None

# Settings blocks a run refuses: an unknown key, old names and old shapes, keys out of their block.
REFUSED = [
    {"no-such-setting": 1},
    {"index-hopping": "off"},
    {"soup-rank-window": {"first-rank": 45001, "last-rank": 90000}},
    {"ambient-rank-window": {"first-rank": 45001, "last-rank": 90000}},
    {"ambient": {"rank-window": None}},
    {"cell-calling": True},
    {"bam-pass": False},
    {"read-floor": 10},
    {"bam-pass": {"read-classes": True}},
    {"fastq-full-count": True},
    {"bam-pass": {"satellite-edits": True}},
    {"index-hopping": {"min-frac": 0.5}},
    {"index-hopping": {"min-frac": 1.5}},
    {"index-hopping": {"min-frac": "0.8"}},
    {"ambient": {"umi-window": [10]}},
    {"ambient": {"umi-window": [10, 100, 1000]}},
    {"ambient": {"umi-window": [0, 100]}},
    {"ambient": {"umi-window": "10-100"}},
    {"umi-window": [10, 100]},
]


# --- What qc.smk defines ------------------------------------------------------------------------


def smk_text():
    return QC_SMK.read_text(encoding="utf-8")


def smk_dict(name):
    """A dict literal assigned at the top level of qc.smk, from `NAME = {` to the closing `}`."""
    match = re.search(r"^{} = (\{{.*?^\}})".format(name), smk_text(), re.S | re.M)
    assert match, "{} not found in {}".format(name, QC_SMK)
    return ast.literal_eval(match.group(1))


def smk_function(name):
    """A top-level function of qc.smk, compiled on its own."""
    lines = smk_text().split("\n")
    start = next(i for i, line in enumerate(lines) if line.startswith("def {}(".format(name)))
    end = start + 1
    while end < len(lines) and (not lines[end] or lines[end][0] in " \t#"):
        end += 1
    namespace = {}
    exec("\n".join(lines[start:end]), namespace)
    return namespace[name]


QC_DEFAULTS = smk_dict("QC_DEFAULTS")
merge = smk_function("qc_merge_settings")


def qc_schema():
    return json.loads(SCHEMA.read_text(encoding="utf-8"))["properties"]["params"]["properties"]["qc"]


# --- A small validator of the keywords qc.json uses -------------------------------------------


TYPES = {
    "object": lambda v: isinstance(v, dict),
    "array": lambda v: isinstance(v, list),
    "string": lambda v: isinstance(v, str),
    "boolean": lambda v: isinstance(v, bool),
    "integer": lambda v: isinstance(v, int) and not isinstance(v, bool),
    "number": lambda v: isinstance(v, (int, float)) and not isinstance(v, bool),
    "null": lambda v: v is None,
}
KEYWORDS = {
    "description", "type", "properties", "additionalProperties", "required", "enum", "minimum",
    "maximum", "minLength", "minItems", "maxItems", "items", "pattern", "anyOf", "$schema",
    "exclusiveMinimum",
}


def errors(schema, value, path):
    """The reasons value fails schema, empty when it passes."""
    unknown = set(schema) - KEYWORDS
    assert not unknown, "{}: the test's validator does not know {}".format(path, sorted(unknown))
    if "anyOf" in schema:
        if all(errors(option, value, path) for option in schema["anyOf"]):
            return ["{}: matches none of its forms".format(path)]
    if "type" in schema:
        types = [schema["type"]] if isinstance(schema["type"], str) else schema["type"]
        if not any(TYPES[t](value) for t in types):
            return ["{}: {!r} is not of type {}".format(path, value, types)]
    found = []
    if "enum" in schema and value not in schema["enum"]:
        found.append("{}: {!r} is not one of {}".format(path, value, schema["enum"]))
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        if "minimum" in schema and value < schema["minimum"]:
            found.append("{}: below {}".format(path, schema["minimum"]))
        if "maximum" in schema and value > schema["maximum"]:
            found.append("{}: above {}".format(path, schema["maximum"]))
        if "exclusiveMinimum" in schema and value <= schema["exclusiveMinimum"]:
            found.append("{}: not above {}".format(path, schema["exclusiveMinimum"]))
    if isinstance(value, str):
        if len(value) < schema.get("minLength", 0):
            found.append("{}: shorter than {}".format(path, schema["minLength"]))
        if "pattern" in schema and not re.search(schema["pattern"], value):
            found.append("{}: does not match {}".format(path, schema["pattern"]))
    if isinstance(value, list):
        if len(value) < schema.get("minItems", 0):
            found.append("{}: fewer than {} items".format(path, schema["minItems"]))
        if len(value) > schema.get("maxItems", len(value)):
            found.append("{}: more than {} items".format(path, schema["maxItems"]))
        for i, item in enumerate(value):
            found += errors(schema.get("items", {}), item, "{}[{}]".format(path, i))
    if isinstance(value, dict):
        properties = schema.get("properties", {})
        for key in schema.get("required", []):
            if key not in value:
                found.append("{}: {} is required".format(path, key))
        for key, item in value.items():
            where = "{}.{}".format(path, key)
            if key in properties:
                found += errors(properties[key], item, where)
            elif schema.get("additionalProperties", True) is False:
                found.append("{}: not a setting".format(where))
            elif isinstance(schema.get("additionalProperties"), dict):
                found += errors(schema["additionalProperties"], item, where)
    return found


def check(qc_block):
    """Whether params.qc passes the schema: by the validator above and, when installed, by
    jsonschema on the whole schema, which must agree."""
    passes = not errors(qc_schema(), qc_block, "params.qc")
    if jsonschema is not None:
        full = json.loads(SCHEMA.read_text(encoding="utf-8"))
        validator = jsonschema.Draft7Validator(full)
        assert validator.is_valid({"params": {"qc": qc_block}}) == passes, qc_block
    return passes


# --- A small reader of the YAML the blocks use ----------------------------------------------------


def strip_comment(line):
    quote = None
    for i, char in enumerate(line):
        if quote:
            if char == quote:
                quote = None
        elif char in "'\"":
            quote = char
        elif char == "#" and (i == 0 or line[i - 1] in " \t"):
            return line[:i].rstrip()
    return line.rstrip()


def split_flow(text):
    parts, depth, quote, current = [], 0, None, ""
    for char in text:
        if quote:
            quote = None if char == quote else quote
        elif char in "'\"":
            quote = char
        elif char in "[{":
            depth += 1
        elif char in "]}":
            depth -= 1
        elif char == "," and depth == 0:
            parts.append(current)
            current = ""
            continue
        current += char
    return parts + [current]


def scalar(text):
    text = text.strip()
    if text in ("true", "false"):
        return text == "true"
    if text in ("", "~", "null"):
        return None
    if text == "{}":
        return {}
    if text.startswith("[") and text.endswith("]"):
        inner = text[1:-1].strip()
        return [scalar(part) for part in split_flow(inner)] if inner else []
    if text[0] == text[-1] == "'":
        return text[1:-1].replace("''", "'")
    if text[0] == text[-1] == '"':
        return json.loads(text)
    for kind in (int, float):
        try:
            return kind(text)
        except ValueError:
            pass
    return text


def read_block(lines):
    """A YAML block of mappings, one key per line, as dicts; a key with nothing beneath is None."""
    root, opened = {}, []
    stack = [(-1, root)]
    for raw in lines:
        line = strip_comment(raw)
        if not line.strip():
            continue
        indent = len(line) - len(line.lstrip(" "))
        key, _, value = line.strip().partition(":")
        while stack[-1][0] >= indent:
            stack.pop()
        parent = stack[-1][1]
        if value.strip():
            parent[key] = scalar(value)
        else:
            parent[key] = {}
            opened.append((parent, key))
            stack.append((indent, parent[key]))
    for parent, key in opened:
        if parent[key] == {}:
            parent[key] = None
    if yaml is not None:
        assert yaml.safe_load("\n".join(lines)) == root, "the test's YAML reader and PyYAML differ"
    return root


def template_qc_block(path):
    """The commented params.qc block of a config template, uncommented and read."""
    lines = path.read_text(encoding="utf-8").split("\n")
    start = lines.index("  # qc:")
    end = start + 1
    while end < len(lines) and lines[end].startswith("  #"):
        end += 1
    return read_block([line[4:] for line in lines[start:end]])["qc"]


def config_qc_block(path):
    """The params.qc block of a config file, or None when it has none."""
    lines = path.read_text(encoding="utf-8").split("\n")
    if "  qc:" not in lines:
        return None
    start = lines.index("  qc:")
    end = start + 1
    while end < len(lines) and (not lines[end].strip() or lines[end].startswith("   ")):
        end += 1
    return read_block([line[2:] for line in lines[start:end]])["qc"]


# --- Tests --------------------------------------------------------------------------------------


def leaves(tree, prefix=()):
    """Paths of the keys of a settings tree, blocks and values alike."""
    for key, value in tree.items():
        yield prefix + (key,)
        if isinstance(value, dict):
            yield from leaves(value, prefix + (key,))


def schema_keys(schema, prefix=()):
    """Paths of the keys the schema lists, through every block with properties of its own."""
    for key, entry in schema.get("properties", {}).items():
        yield prefix + (key,)
        yield from schema_keys(entry, prefix + (key,))


def test_defaults_and_schema_name_the_same_keys():
    in_defaults = set(leaves(QC_DEFAULTS))
    in_schema = set(schema_keys(qc_schema()))
    assert in_defaults == in_schema, (
        "keys of QC_DEFAULTS without a schema entry: {}; schema entries without a default: {}".format(
            sorted(in_defaults - in_schema), sorted(in_schema - in_defaults)
        )
    )


def test_every_block_refuses_an_unknown_key():
    def walk(schema, path):
        if "properties" in schema:
            assert schema.get("additionalProperties") is False, "{} accepts any key".format(path)
            for key, entry in schema["properties"].items():
                walk(entry, "{}.{}".format(path, key))

    walk(qc_schema(), "params.qc")


def test_defaults_pass_and_wrong_keys_fail():
    assert check(QC_DEFAULTS), errors(qc_schema(), QC_DEFAULTS, "params.qc")
    assert check({}) and check(None)
    for block in REFUSED:
        assert not check(block), "accepted: {}".format(block)
    # A key moved out of its block, up beside the block, is refused.
    for path in leaves(QC_DEFAULTS):
        if len(path) < 2 or path[-1] in dict(leaves_at(QC_DEFAULTS, path[:-2])):
            continue
        moved = build(path[:-2] + path[-1:], get(QC_DEFAULTS, path))
        assert not check(moved), "accepted {} outside its block".format(".".join(path))


def leaves_at(tree, path):
    return get(tree, path).items() if path else tree.items()


def get(tree, path):
    for key in path:
        tree = tree[key]
    return tree


def build(path, value):
    for key in reversed(path):
        value = {key: value}
    return value


def test_templates_list_the_defaults():
    assert TEMPLATES, "no config template found"
    for path in TEMPLATES:
        assert template_qc_block(path) == QC_DEFAULTS, "{} differs from QC_DEFAULTS".format(path)


def test_test_configs_pass_the_schema():
    for path in TEST_CONFIGS:
        block = config_qc_block(path)
        if block is not None:
            assert check(block), errors(qc_schema(), block, "params.qc")


def test_merge():
    assert merge(QC_DEFAULTS, None) == QC_DEFAULTS
    assert merge(QC_DEFAULTS, {}) == QC_DEFAULTS
    before = json.dumps(QC_DEFAULTS, sort_keys=True)
    for path in leaves(QC_DEFAULTS):
        if len(path) < 2:
            continue
        merged = merge(QC_DEFAULTS, build(path, "given"))
        assert get(merged, path) == "given"
        for sibling, value in leaves_at(QC_DEFAULTS, path[:-1]):
            if sibling != path[-1]:
                assert get(merged, path[:-1] + (sibling,)) == value
    assert json.dumps(QC_DEFAULTS, sort_keys=True) == before, "the merge changed QC_DEFAULTS"


def test_schema_file_format():
    text = SCHEMA.read_text(encoding="utf-8")
    assert json.dumps(json.loads(text), indent=2, ensure_ascii=False) + "\n" == text


def test_min_frac_bounds():
    # swappedDrops' min.frac: above 0.5 (a tie must stay below it) and at most 1.
    for value in (0.51, 0.8, 1, 1.0):
        assert check({"index-hopping": {"min-frac": value}}), value
    for value in (0.5, 0.2, 0, 1.01, True):
        assert not check({"index-hopping": {"min-frac": value}}), value


if __name__ == "__main__":
    tests = [(name, f) for name, f in sorted(globals().items()) if name.startswith("test_")]
    failed = 0
    for name, test in tests:
        try:
            test()
            print("ok   ", name)
        except AssertionError as err:
            failed += 1
            print("FAIL ", name, err)
    print("jsonschema: {}; PyYAML: {}".format(jsonschema is not None, yaml is not None))
    sys.exit(1 if failed else 0)
