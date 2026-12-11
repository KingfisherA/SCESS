# Makes the Windows installer's wizard images (src/Viewer/Platform/Windows/Installer) from
# Assets/Icon/SCESS Icon.png. Run it again after changing the icon.
#
#   ./Scripts/MakeInstallerImages.ps1
#
# Uses only .NET (System.Drawing), so it runs in Windows PowerShell 5.1 or PowerShell 7 on Windows.
# Writes, for each DPI scale Inno Setup picks from (100% to 250%):
#   WizardImage-<w>x<h>.png      the teal orbital panel on the left of the Welcome and Finished pages
#                                (aspect ratio 164:314, the sizes of Inno Setup's WizardImageFile)
#   WizardSmallImage-<n>.png     the icon at the top right of the other pages (WizardSmallImageFile)
# The stars are placed from a fixed seed, so the images are the same every time.

param(
    [string]$Icon = (Join-Path $PSScriptRoot '..\Assets\Icon\SCESS Icon.png'),
    [string]$Destination = (Join-Path $PSScriptRoot '..\src\Viewer\Platform\Windows\Installer')
)

$ErrorActionPreference = 'Stop'
Add-Type -AssemblyName System.Drawing

# Image areas at 100%, 125%, 150%, 175%, 200% and 250% (Inno Setup's WizardImageFile and
# WizardSmallImageFile topics)
$WizardSizes = @(@(202, 386), @(269, 515), @(336, 643), @(403, 772), @(430, 824), @(534, 1022))
$SmallSizes = @(58, 77, 97, 116, 124, 159)

$Icon = (Resolve-Path $Icon).Path
New-Item -ItemType Directory -Force $Destination | Out-Null
$Destination = (Resolve-Path $Destination).Path
Get-ChildItem $Destination -Filter 'Wizard*.png' | Remove-Item

function New-Color([string]$hex, [int]$alpha = 255) {
    $c = [System.Drawing.ColorTranslator]::FromHtml($hex)
    return [System.Drawing.Color]::FromArgb($alpha, $c.R, $c.G, $c.B)
}

function New-Canvas([int]$width, [int]$height) {
    $bitmap = New-Object System.Drawing.Bitmap($width, $height, [System.Drawing.Imaging.PixelFormat]::Format32bppArgb)
    $graphics = [System.Drawing.Graphics]::FromImage($bitmap)
    $graphics.CompositingQuality = [System.Drawing.Drawing2D.CompositingQuality]::HighQuality
    $graphics.InterpolationMode = [System.Drawing.Drawing2D.InterpolationMode]::HighQualityBicubic
    $graphics.PixelOffsetMode = [System.Drawing.Drawing2D.PixelOffsetMode]::HighQuality
    $graphics.SmoothingMode = [System.Drawing.Drawing2D.SmoothingMode]::AntiAlias
    $graphics.TextRenderingHint = [System.Drawing.Text.TextRenderingHint]::AntiAliasGridFit
    return $bitmap, $graphics
}

# A soft round glow: colour at the centre fading to transparent at radius
function Add-Glow($graphics, [single]$x, [single]$y, [single]$radius, [System.Drawing.Color]$color) {
    $path = New-Object System.Drawing.Drawing2D.GraphicsPath
    $path.AddEllipse($x - $radius, $y - $radius, 2 * $radius, 2 * $radius)
    $brush = New-Object System.Drawing.Drawing2D.PathGradientBrush($path)
    $brush.CenterColor = $color
    $brush.SurroundColors = @([System.Drawing.Color]::FromArgb(0, $color.R, $color.G, $color.B))
    $graphics.FillPath($brush, $path)
    $brush.Dispose()
    $path.Dispose()
}

function Draw-Image($graphics, [System.Drawing.Image]$image, [single]$x, [single]$y, [single]$size) {
    $attributes = New-Object System.Drawing.Imaging.ImageAttributes
    $attributes.SetWrapMode([System.Drawing.Drawing2D.WrapMode]::TileFlipXY)
    $rect = [System.Drawing.Rectangle]::new([int]$x, [int]$y, [int]$size, [int]$size)
    $graphics.DrawImage($image, $rect, 0, 0, $image.Width, $image.Height, [System.Drawing.GraphicsUnit]::Pixel, $attributes)
    $attributes.Dispose()
}

function Draw-CentredText($graphics, [string]$text, [string]$fontName, [System.Drawing.FontStyle]$style,
                          [single]$size, [System.Drawing.Color]$color, [single]$width, [single]$y) {
    $font = New-Object System.Drawing.Font($fontName, $size, $style, [System.Drawing.GraphicsUnit]::Pixel)
    $brush = New-Object System.Drawing.SolidBrush($color)
    $format = New-Object System.Drawing.StringFormat
    $format.Alignment = [System.Drawing.StringAlignment]::Center
    $graphics.DrawString($text, $font, $brush, ([System.Drawing.RectangleF]::new(0, $y, $width, $size * 3)), $format)
    $format.Dispose()
    $brush.Dispose()
    $font.Dispose()
}

function Save-Png([System.Drawing.Bitmap]$bitmap, [string]$name) {
    $path = Join-Path $Destination $name
    $bitmap.Save($path, [System.Drawing.Imaging.ImageFormat]::Png)
    Write-Host "Wrote $path"
}

$iconImage = [System.Drawing.Image]::FromFile($Icon)
try {
    # ---- Wizard image: the icon in an atom's orbitals, on dark teal ----------------------------------
    foreach ($size in $WizardSizes) {
        $w = $size[0]; $h = $size[1]
        $s = $w / 202.0 # scale relative to 100%
        $bitmap, $graphics = New-Canvas $w $h
        try {
            # Dark teal, lighter at the top
            $sky = New-Object System.Drawing.Drawing2D.LinearGradientBrush(
                (New-Object System.Drawing.Point(0, 0)), (New-Object System.Drawing.Point(0, $h)),
                (New-Color '#145550'), (New-Color '#031314'))
            $blend = New-Object System.Drawing.Drawing2D.ColorBlend(3)
            $blend.Colors = @((New-Color '#145550'), (New-Color '#0a2b2c'), (New-Color '#031314'))
            $blend.Positions = @([single]0, [single]0.45, [single]1)
            $sky.InterpolationColors = $blend
            $graphics.FillRectangle($sky, 0, 0, $w, $h)
            $sky.Dispose()

            # Specks of light: the same pattern at every size
            $random = New-Object System.Random(1977)
            for ($i = 0; $i -lt 140; $i++) {
                $x = $random.NextDouble() * $w
                $y = $random.NextDouble() * $h
                $r = (0.35 + 1.1 * [Math]::Pow($random.NextDouble(), 3)) * $s
                $alpha = 40 + $random.Next(140)
                $tint = @('#ffffff', '#c9f5ea', '#8fe3cf')[$random.Next(3)]
                $brush = New-Object System.Drawing.SolidBrush((New-Color $tint $alpha))
                $graphics.FillEllipse($brush, [single]($x - $r), [single]($y - $r), [single](2 * $r), [single](2 * $r))
                $brush.Dispose()
            }
            # An atom's three orbits around the icon, with glowing electrons
            $cx = [single]($w / 2); $cy = [single]($h * 0.36)
            $rx = [single](96 * $s); $ry = [single](34 * $s)
            foreach ($angle in @(0, 60, 120)) {
                $state = $graphics.Save()
                $graphics.TranslateTransform($cx, $cy)
                $graphics.RotateTransform($angle)
                $pen = New-Object System.Drawing.Pen((New-Color '#5fe0c0' 70), [single](1.3 * $s))
                $graphics.DrawEllipse($pen, -$rx, -$ry, 2 * $rx, 2 * $ry)
                $pen.Dispose()
                $graphics.Restore($state)
                # An electron on each orbit
                $t = ($angle + 35) * [Math]::PI / 180
                $a = $angle * [Math]::PI / 180
                $ex = $rx * [Math]::Cos($t); $ey = $ry * [Math]::Sin($t)
                $x = [single]($cx + $ex * [Math]::Cos($a) - $ey * [Math]::Sin($a))
                $y = [single]($cy + $ex * [Math]::Sin($a) + $ey * [Math]::Cos($a))
                Add-Glow $graphics $x $y ([single](9 * $s)) (New-Color '#9ff5e0' 170)
                $brush = New-Object System.Drawing.SolidBrush((New-Color '#e8fff9'))
                $graphics.FillEllipse($brush, $x - 2.2 * $s, $y - 2.2 * $s, 4.4 * $s, 4.4 * $s)
                $brush.Dispose()
            }

            # A soft glow behind the icon, then the icon
            Add-Glow $graphics $cx $cy ([single](95 * $s)) (New-Color '#3fc9a8' 40)
            $iconSize = [single](132 * $s)
            Draw-Image $graphics $iconImage ($cx - $iconSize / 2) ($cy - $iconSize / 2) $iconSize

            # Name and what it stands for
            Draw-CentredText $graphics 'SCESS' 'Segoe UI Semibold' ([System.Drawing.FontStyle]::Regular) ([single](34 * $s)) `
                (New-Color '#ffffff') $w ([single]($h * 0.575))
            Draw-CentredText $graphics "Schr$([char]0x00F6)dinger's Cat's" 'Segoe UI' ([System.Drawing.FontStyle]::Regular) ([single](11.5 * $s)) `
                (New-Color '#f2a65a') $w ([single]($h * 0.575 + 48 * $s))
            Draw-CentredText $graphics 'Electronic System Solver' 'Segoe UI' ([System.Drawing.FontStyle]::Regular) ([single](11.5 * $s)) `
                (New-Color '#f2a65a') $w ([single]($h * 0.575 + 64 * $s))

            Save-Png $bitmap "WizardImage-${w}x${h}.png"
        }
        finally {
            $graphics.Dispose()
            $bitmap.Dispose()
        }
    }

    # ---- Small wizard image: the icon -------------------------------------------------------------
    foreach ($n in $SmallSizes) {
        $bitmap, $graphics = New-Canvas $n $n
        try {
            $graphics.CompositingMode = [System.Drawing.Drawing2D.CompositingMode]::SourceCopy
            Draw-Image $graphics $iconImage 0 0 $n
            Save-Png $bitmap "WizardSmallImage-$n.png"
        }
        finally {
            $graphics.Dispose()
            $bitmap.Dispose()
        }
    }
}
finally {
    $iconImage.Dispose()
}
