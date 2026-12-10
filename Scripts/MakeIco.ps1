# Makes the Windows icon, Assets/Icon/SCESS.ico, from Assets/Icon/SCESS Icon.png (rendered from the
# SVG by Scripts/Generate_Icons.sh). Run it again after regenerating the PNG.
#
#   ./Scripts/MakeIco.ps1 [-Source <png>] [-Destination <ico>]
#
# Uses only .NET (System.Drawing), so it runs in Windows PowerShell 5.1 or PowerShell 7 on Windows.
# The icon has the sizes Windows uses for executables, windows and the taskbar at 100-200% scaling.
# Each image is stored PNG-compressed, which Windows Vista and later read at every size.
#
# The build embeds the .ico in ViewerSCESS.exe (src/Viewer/Platform/ViewerSCESS.rc) as the
# executable's icon. Its resource name, GLFW_ICON, is the one GLFW loads for its windows' title bar
# and taskbar icon.

param(
    [string]$Source = (Join-Path $PSScriptRoot '..\Assets\Icon\SCESS Icon.png'),
    [string]$Destination = (Join-Path $PSScriptRoot '..\Assets\Icon\SCESS.ico')
)

$ErrorActionPreference = 'Stop'
Add-Type -AssemblyName System.Drawing

$Sizes = @(16, 20, 24, 32, 40, 48, 64, 96, 128, 256)

$Source = (Resolve-Path $Source).Path
$Destination = [System.IO.Path]::GetFullPath($Destination)

# Renders the source at size x size and returns it as PNG bytes
function ConvertTo-PngBytes([System.Drawing.Image]$image, [int]$size) {
    $bitmap = New-Object System.Drawing.Bitmap($size, $size, [System.Drawing.Imaging.PixelFormat]::Format32bppArgb)
    try {
        $graphics = [System.Drawing.Graphics]::FromImage($bitmap)
        try {
            $graphics.CompositingMode = [System.Drawing.Drawing2D.CompositingMode]::SourceCopy
            $graphics.CompositingQuality = [System.Drawing.Drawing2D.CompositingQuality]::HighQuality
            $graphics.InterpolationMode = [System.Drawing.Drawing2D.InterpolationMode]::HighQualityBicubic
            $graphics.PixelOffsetMode = [System.Drawing.Drawing2D.PixelOffsetMode]::HighQuality
            $graphics.SmoothingMode = [System.Drawing.Drawing2D.SmoothingMode]::HighQuality
            # Clamp sampling at the edges, so they don't fade into transparency
            $attributes = New-Object System.Drawing.Imaging.ImageAttributes
            $attributes.SetWrapMode([System.Drawing.Drawing2D.WrapMode]::TileFlipXY)
            $graphics.DrawImage($image, (New-Object System.Drawing.Rectangle(0, 0, $size, $size)),
                0, 0, $image.Width, $image.Height, [System.Drawing.GraphicsUnit]::Pixel, $attributes)
            $attributes.Dispose()
        }
        finally {
            $graphics.Dispose()
        }
        $stream = New-Object System.IO.MemoryStream
        try {
            $bitmap.Save($stream, [System.Drawing.Imaging.ImageFormat]::Png)
            return , $stream.ToArray()
        }
        finally {
            $stream.Dispose()
        }
    }
    finally {
        $bitmap.Dispose()
    }
}

$image = [System.Drawing.Image]::FromFile($Source)
try {
    if ($image.Width -ne $image.Height) {
        throw "$Source is $($image.Width)x$($image.Height); the icon needs a square image."
    }
    $images = foreach ($size in $Sizes) {
        if ($size -gt $image.Width) {
            Write-Warning "Skipping ${size}x${size}: larger than the $($image.Width)x$($image.Height) source"
            continue
        }
        [pscustomobject]@{ Size = $size; Png = (ConvertTo-PngBytes $image $size) }
    }
}
finally {
    $image.Dispose()
}

# ICO layout: ICONDIR (6 bytes), one ICONDIRENTRY (16 bytes) per image, then the images
$file = New-Object System.IO.MemoryStream
$writer = New-Object System.IO.BinaryWriter($file)
$writer.Write([uint16]0)              # Reserved
$writer.Write([uint16]1)              # Type: icon
$writer.Write([uint16]$images.Count)  # Number of images
$offset = 6 + 16 * $images.Count
foreach ($entry in $images) {
    $dimension = if ($entry.Size -ge 256) { 0 } else { $entry.Size } # 0 means 256
    $writer.Write([byte]$dimension)   # Width
    $writer.Write([byte]$dimension)   # Height
    $writer.Write([byte]0)            # Colours in the palette (none)
    $writer.Write([byte]0)            # Reserved
    $writer.Write([uint16]1)          # Colour planes
    $writer.Write([uint16]32)         # Bits per pixel
    $writer.Write([uint32]$entry.Png.Length)
    $writer.Write([uint32]$offset)
    $offset += $entry.Png.Length
}
foreach ($entry in $images) {
    $writer.Write([byte[]]$entry.Png)
}
$writer.Flush()
[System.IO.File]::WriteAllBytes($Destination, $file.ToArray())
$writer.Dispose()

Write-Host "Wrote $Destination ($(($images | ForEach-Object Size) -join ', ') px)"
