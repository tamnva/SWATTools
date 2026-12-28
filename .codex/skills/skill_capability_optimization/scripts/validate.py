"""Check the SWATTools agent/skill map. Requires PyYAML, like quick_validate."""
from __future__ import annotations

import re
import tomllib
from pathlib import Path

import yaml


def validate(root: Path) -> list[str]:
    """Return structural errors without loading agents or modifying the project."""
    root = root.resolve()
    errors = []
    guide = root / "AGENTS.md"
    agents = sorted((root / ".codex/agents").glob("*.toml"))
    skills = sorted(p / "SKILL.md" for p in (root / ".codex/skills").glob("*")
                    if p.is_dir() and not p.name.startswith("."))
    if not skills:
        errors.append("Expected project skills")
    routes = {}
    owners = {p.stem for p in agents}
    framework = root / ".codex/research_framework.md"
    references = (root / ".codex/skills").glob("*/references/*.md")
    for path in [guide, framework, *agents, *skills, *references]:
        label = path.relative_to(root)
        try:
            text = path.read_text(encoding="utf-8-sig")
            if path in agents:
                data = tomllib.loads(text)
                expected = path.stem
                instructions = data.get("developer_instructions")
                if not isinstance(instructions, str) or not instructions.strip():
                    raise ValueError("missing developer_instructions")
            elif path in skills:
                header = re.match(r"\A---\n(.*?)\n---\n", text, re.S)
                if not header:
                    raise ValueError("missing YAML frontmatter")
                data = yaml.safe_load(header[1])
                expected = path.parent.name
            elif path == guide:
                data = None
                declared = set(re.findall(r"\bagent_[\w-]+", text))
                for name in sorted(owners - declared):
                    errors.append(f"{name}: not routed in AGENTS.md")
            if path in agents or path in skills:
                prefix = "agent_" if path in agents else "skill_"
                if not expected.startswith(prefix):
                    errors.append(f"{label}: expected {prefix} prefix")
                if not isinstance(data, dict) or data.get("name") != expected:
                    raise ValueError("name must match file or skill directory")
                if not isinstance(data.get("description"), str) or not data["description"].strip():
                    errors.append(f"{label}: missing description")
        except (OSError, ValueError, yaml.YAMLError) as exc:
            errors.append(f"{label}: {exc}")
            continue

        for name in set(re.findall(r"\bagent_[\w-]+", text)) - owners:
            errors.append(f"{label}: unknown agent {name}")
        targets = {root / ref for ref in re.findall(r"\.codex/skills/[\w-]+/SKILL\.md", text)}
        if path in agents:
            targets.update(root / ref for ref in re.findall(r"(?:\.codex|tests)/[\w./-]+\.md\b", instructions))
        for ref in re.findall(r"\]\(([^)#]+)", text):
            if "://" not in ref:
                targets.add((path.parent / ref).resolve())
        for target in targets:
            if not target.is_file():
                errors.append(f"{label}: missing {target}")
        routes[path] = targets

    pending = [guide, *agents]
    visited = set()
    while pending:
        path = pending.pop()
        if path not in visited:
            visited.add(path)
            pending.extend(routes.get(path, ()))
    for path in set(skills) - visited:
        errors.append(f"{path.parent.name}: unreachable from agents or AGENTS.md")
    return errors


if __name__ == "__main__":
    problems = validate(Path(__file__).resolve().parents[4])
    if problems:
        raise SystemExit("\n".join(sorted(problems)))
    print("Skill metadata, links, routing and any agent profiles passed.")
