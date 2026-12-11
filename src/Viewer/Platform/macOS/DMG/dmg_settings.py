# dmgbuild settings for the SCESS disk image, used by cmake/MakeDmg.cmake (the package target on
# macOS, cmake/SCESSDmg.cmake):
#
#   dmgbuild -s dmg_settings.py -D app=<SCESS.app> -D background=<.tiff> -D icon=<.icns> \
#            SCESS SCESS-<version>-<arch>.dmg
#
# The window shows the app and a link to /Applications on Background.tiff, made by
# Scripts/Generate_DmgBackground.sh: the icon positions below must match the ones it draws around.
import os.path

app = defines["app"]  # noqa: F821 (defines is given by dmgbuild)
app_name = os.path.basename(app)

format = "ULMO"  # LZMA (macOS 10.15 and later)
filesystem = "APFS"

files = [app]
symlinks = {"Applications": "/Applications"}
# Not hide_extensions: it sets Finder information on the bundle's folder, which breaks its
# signature (codesign --strict), and Finder hides the .app extension already

icon = defines["icon"]  # noqa: F821 (the volume's icon)
background = defines["background"]  # noqa: F821

# 660x440 points, centred on a 1440x900 screen. The background is 660x420: Finder takes the height
# of the title bar, and of any bars the user's settings show, from the window
window_rect = ((390, 230), (660, 440))
default_view = "icon-view"
show_status_bar = False
show_tab_view = False
show_toolbar = False
show_pathbar = False
show_sidebar = False

icon_size = 128
text_size = 13
label_pos = "bottom"
arrange_by = None
icon_locations = {
    app_name: (165, 160),
    "Applications": (495, 160),
}
