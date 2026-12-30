"""Compare instruction sizes without printing file contents or contacting a service."""
from __future__ import annotations

import argparse
from pathlib import Path

SKILLS = Path(__file__).resolve().parents[2]


def measure(path: Path) -> tuple[int, int]:
    """Count characters and whitespace-separated words with normalized newlines."""
    text = path.read_text(encoding="utf-8-sig")
    return len(text), len(text.split())


def main() -> None:
    """Summarize the specified reads, or show the largest skill entry points."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sources", nargs="*", help="project skill names or Markdown paths")
    args = parser.parse_args()
    if args.sources:
        files = [(s, Path(s) if s.lower().endswith(".md") else SKILLS / s / "SKILL.md")
                 for s in args.sources]
    else:
        files = [(p.parent.name, p) for p in sorted(SKILLS.glob("skill_*/SKILL.md"))]
    if not files:
        parser.error("No project skills found")
    try:
        rows = [(*measure(path), label) for label, path in files]
    except (OSError, UnicodeError) as error:
        parser.error(str(error))

    if not args.sources:
        rows = sorted(rows, reverse=True)[:5]
    elif len(rows) > 1:
        rows.append((sum(c for c, _, _ in rows), sum(w for _, w, _ in rows), "selected reads"))
    print(" chars  words  ~tokens (4 chars/token, not actual usage)")
    for chars, words, label in rows:
        print(f"{chars:6} {words:6} {((chars + 3) // 4):8}  {label}")


if __name__ == "__main__":
    main()
