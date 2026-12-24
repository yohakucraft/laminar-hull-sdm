"""Draw figures/noise-by-level.svg from results/levels.csv (Python standard library only)."""
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SOURCE = ROOT / "results" / "levels.csv"
TARGET = ROOT / "figures" / "noise-by-level.svg"

FONT = "-apple-system, BlinkMacSystemFont, 'Segoe UI', Helvetica, Arial, sans-serif"
INK, MUTED, GRID, AXIS = "#1f2328", "#57606a", "#eaeef2", "#8c959f"
LAYERS, FILTERS = "#0969da", "#bc4c00"

WIDTH, HEIGHT = 780, 430
LEFT, RIGHT, TOP, BOTTOM = 76, 744, 76, 366
Y_MIN, Y_MAX = -160, -40


def x_at(level: float) -> float:
    return LEFT + level * (RIGHT - LEFT)


def y_at(db: float) -> float:
    return TOP + (Y_MAX - db) / (Y_MAX - Y_MIN) * (BOTTOM - TOP)


def text(x: float, y: float, content: str, style: str, anchor: str = "start") -> str:
    return f'<text x="{x:.1f}" y="{y:.1f}" class="{style}" text-anchor="{anchor}">{content}</text>'


def line(x1: float, y1: float, x2: float, y2: float, color: str, extra: str = "") -> str:
    return f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{color}"{extra}/>'


def curve(points: list, color: str, extra: str) -> str:
    path = " ".join(f"{x_at(x):.1f},{y_at(y):.1f}" for x, y in points)
    return f'<polyline points="{path}" fill="none" stroke="{color}" stroke-width="2" stroke-linejoin="round"{extra}/>'


def main() -> None:
    with SOURCE.open(encoding="utf-8", newline="") as file:
        rows = [{key: float(value) for key, value in row.items()} for row in csv.DictReader(file)]
    layers = [(row["level"], row["layers_and_filters_db"]) for row in rows]
    filters = [(row["level"], row["filters_alone_db"]) for row in rows]

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {WIDTH} {HEIGHT}" width="{WIDTH}" height="{HEIGHT}" role="img" aria-labelledby="title desc">',
        '<title id="title">Noise next to a 1 kHz sine at 2.8224 Mbit/s, by the level of the sine</title>',
        '<desc id="desc">With the feedback filters alone the noise rises from about −143 dB for small sines to −45 dB at full scale. With two IIR shapers layered on top it stays near −149 dB up to a level of 0.4 and below −126 dB up to 0.65. From 0.75 on both are the same.</desc>',
        f"<style>text {{ font-family: {FONT}; fill: {INK}; }} .title {{ font-size: 15px; font-weight: 600; }} "
        f".note {{ font-size: 11.5px; fill: {MUTED}; }} "
        f".tick {{ font-size: 11px; fill: {MUTED}; font-variant-numeric: tabular-nums; }}</style>",
        f'<rect x="0.5" y="0.5" width="{WIDTH - 1}" height="{HEIGHT - 1}" rx="8" fill="#ffffff" stroke="#d0d7de"/>',
        text(24, 31, "Noise from 0 to 20 kHz next to a 1 kHz sine at 2.8224 Mbit/s (dB)", "title"),
        text(24, 51, "0 dB is the power of a full-scale sine.", "note"),
    ]
    for db in range(Y_MIN, Y_MAX + 1, 20):
        parts.append(line(LEFT, y_at(db), RIGHT, y_at(db), GRID))
        parts.append(text(LEFT - 10, y_at(db) + 4, f"{db}".replace("-", "−"), "tick", "end"))
    # The dashes let the other curve show through where both are the same.
    parts.append(curve(layers, LAYERS, ""))
    parts.append(curve(filters, FILTERS, ' stroke-dasharray="6,4"'))
    for y, name, color, extra in (
        (96, "feedback filters alone", FILTERS, ' stroke-width="2" stroke-dasharray="6,4"'),
        (116, "with two IIR shapers for small inputs", LAYERS, ' stroke-width="2"'),
    ):
        parts.append(line(92, y, 120, y, color, extra))
        parts.append(text(128, y + 4, name, "note"))
    parts.append(line(LEFT, BOTTOM, RIGHT, BOTTOM, AXIS))
    for tenths in range(0, 11, 2):
        x = x_at(tenths / 10)
        parts.append(line(x, BOTTOM, x, BOTTOM + 5, AXIS))
        parts.append(text(x, BOTTOM + 19, f"{tenths / 10:.1f}", "tick", "middle"))
    parts.append(text((LEFT + RIGHT) / 2, BOTTOM + 42, "Level of the sine (full scale is 1)", "note", "middle"))
    parts.append("</svg>\n")

    TARGET.parent.mkdir(exist_ok=True)
    TARGET.write_text("\n".join(parts), encoding="utf-8", newline="\n")
    print(f"wrote {TARGET.relative_to(ROOT).as_posix()}")


if __name__ == "__main__":
    main()
