#!/bin/bash
# Regenerates the macOS disk image's background, src/Viewer/Platform/macOS/DMG/Background.tiff
# (needs Inkscape and macOS). Run it again after changing the design below or the icon positions in
# src/Viewer/Platform/macOS/DMG/dmg_settings.py.
#
# Usage: Scripts/Generate_DmgBackground.sh   (from any directory)
#
# Writes the background as an SVG, renders it at 1x (660x420) and 2x (1320x840) with Inkscape, and
# combines the two into one multi-resolution TIFF with tiffutil, so it is sharp on Retina displays.
# The stars are placed from a fixed seed, so the image is the same every time.
#
# Finder draws the app and Applications icons and their names over the background, at the places
# given in dmg_settings.py (APP_X, APPS_X and ICON_Y below must match). It draws the names in black
# whatever the image (even in Dark appearance), so each name sits on a light pill. The window's
# height depends on the bars the user's Finder settings show (path bar, status bar, tab bar), so
# everything that matters is in the top 300 points, and the background goes on below for a window
# without them.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
OUT="$ROOT/src/Viewer/Platform/macOS/DMG/Background.tiff"

if command -v inkscape >/dev/null 2>&1; then
    INKSCAPE=inkscape
elif [ -x /Applications/Inkscape.app/Contents/MacOS/inkscape ]; then
    INKSCAPE=/Applications/Inkscape.app/Contents/MacOS/inkscape
else
    echo "Inkscape not found (macOS: brew install --cask inkscape)" >&2
    exit 1
fi

# Window content size and icon centres, in points (dmg_settings.py)
W=660
H=420
APP_X=165
APPS_X=495
ICON_Y=160

WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
SVG="$WORK/Background.svg"

# Faint stars, as in the icon: the same pattern every time
stars() {
    awk -v w="$W" -v h="$H" 'BEGIN {
        srand(1926)
        split("#ffffff #d8f5ee #e6fff8", tints, " ")
        for (i = 0; i < 170; i++) {
            x = rand() * w; y = rand() * h
            r = 0.3 + 0.9 * rand() ^ 3
            a = (50 + int(rand() * 150)) / 255
            t = tints[1 + int(rand() * 3)]
            printf "  <circle cx=\"%.1f\" cy=\"%.1f\" r=\"%.2f\" fill=\"%s\" fill-opacity=\"%.2f\"/>\n", x, y, r, t, a
        }
    }'
}

# The atom around the app, as in the icon: three orbits, each with a glowing electron
orbits() {
    for angle in 0 60 120; do
        cat <<EOF
    <g transform="rotate($angle)">
      <ellipse cx="0" cy="0" rx="96" ry="32" fill="none" stroke="#5fd6b4" stroke-opacity="0.45" stroke-width="1.6"/>
      <circle cx="-96" cy="0" r="9" fill="url(#electronGlow)"/>
      <circle cx="-96" cy="0" r="2.8" fill="#d9fff4"/>
    </g>
EOF
    done
}

# The pill behind an icon's name
label_pill() { # <centre x> <width>
    echo "  <rect x=\"$(($1 - $2 / 2))\" y=\"$((ICON_Y + 70))\" width=\"$2\" height=\"22\" rx=\"11\" fill=\"#e2f4ef\" fill-opacity=\"0.9\"/>"
}

ARROW_X0=$((APP_X + 92))
ARROW_X1=$((APPS_X - 92))

cat >"$SVG" <<EOF
<svg xmlns="http://www.w3.org/2000/svg" width="$W" height="$H" viewBox="0 0 $W $H">
  <defs>
    <linearGradient id="background" x1="0" y1="0" x2="0" y2="1">
      <stop offset="0" stop-color="#14494b"/>
      <stop offset="0.5" stop-color="#0b2b2f"/>
      <stop offset="1" stop-color="#04161a"/>
    </linearGradient>
    <radialGradient id="atomGlow">
      <stop offset="0" stop-color="#5fd6b4" stop-opacity="0.22"/>
      <stop offset="1" stop-color="#5fd6b4" stop-opacity="0"/>
    </radialGradient>
    <radialGradient id="appsGlow">
      <stop offset="0" stop-color="#5fd6b4" stop-opacity="0.1"/>
      <stop offset="1" stop-color="#5fd6b4" stop-opacity="0"/>
    </radialGradient>
    <radialGradient id="electronGlow">
      <stop offset="0" stop-color="#9ff5dc" stop-opacity="0.8"/>
      <stop offset="1" stop-color="#9ff5dc" stop-opacity="0"/>
    </radialGradient>
  </defs>
  <rect width="$W" height="$H" fill="url(#background)"/>
$(stars)
  <circle cx="$APP_X" cy="$ICON_Y" r="115" fill="url(#atomGlow)"/>
  <circle cx="$APPS_X" cy="$ICON_Y" r="95" fill="url(#appsGlow)"/>
  <g transform="translate($APP_X $ICON_Y)">
$(orbits)
  </g>

  <text x="$((W / 2))" y="46" text-anchor="middle" font-family="Helvetica Neue" font-weight="500"
        font-size="28" fill="#ffffff">SCESS</text>
  <text x="$((W / 2))" y="68" text-anchor="middle" font-family="Helvetica Neue"
        font-size="13" fill="#f5b26b">Schrödinger's Cat's Electronic System Solver</text>

  <path d="M $ARROW_X0 $ICON_Y H $((ARROW_X1 - 6))" stroke="#f5b26b" stroke-opacity="0.85"
        stroke-width="3" stroke-linecap="round" stroke-dasharray="0.1 9" fill="none"/>
  <path d="M $((ARROW_X1 - 12)) $((ICON_Y - 11)) L $ARROW_X1 $ICON_Y L $((ARROW_X1 - 12)) $((ICON_Y + 11))"
        stroke="#f5b26b" stroke-opacity="0.95" stroke-width="3" stroke-linecap="round"
        stroke-linejoin="round" fill="none"/>

$(label_pill "$APP_X" 110)
$(label_pill "$APPS_X" 110)

  <text x="$((W / 2))" y="296" text-anchor="middle" font-family="Helvetica Neue"
        font-size="13" fill="#bfe3da">Drag SCESS onto Applications to install it</text>
</svg>
EOF

render() { # <width> <output png>
    "$INKSCAPE" "$SVG" --export-type=png --export-width="$1" --export-filename="$2" >/dev/null 2>&1
}

render "$W" "$WORK/Background.png"
render $((W * 2)) "$WORK/Background@2x.png"
mkdir -p "$(dirname "$OUT")"
tiffutil -cathidpicheck "$WORK/Background.png" "$WORK/Background@2x.png" -out "$OUT" 2>/dev/null
echo "Wrote $OUT"
