; SCESS's Windows installer, for Inno Setup 6.7 or later. Compiled by the package target
; (cmake/SCESSInstaller.cmake), which defines:
;
;   AppVersion   SCESS's version, e.g. 1.0.0
;   Arch         x64 or arm64: the architecture SCESS was built for
;   StageDir     where the package target installed SCESS (bin, share\scess\Assets)
;   VCRedist     Visual Studio's vc_redist.<Arch>.exe
;   OutputDir    where SCESS-<AppVersion>-<Arch>-Setup.exe is written
;
; The images are made by Scripts/MakeInstallerImages.ps1.

#if Ver < EncodeVer(6, 7, 0)
  #error Inno Setup 6.7 or later is needed (WizardStyle windows11 and WizardBackColor)
#endif
#ifndef AppVersion
  #error Compile with the package target: cmake --build <build> --target package
#endif
#if Arch != "x64" && Arch != "arm64"
  #error Arch must be x64 or arm64
#endif

#define AppName "SCESS"
#define AppLongName "Schrödinger's Cat's Electronic System Solver"
#define ViewerExe "ViewerSCESS.exe"
#define RepoDir SourcePath + "..\..\..\..\..\"
#define ArchName Arch == "arm64" ? "ARM64" : "x64"
; The C++ runtime SCESS was built against: installed when the machine's is missing or older
#define VCRedistName ExtractFileName(VCRedist)
#define VCRedistVersion GetVersionNumbersString(VCRedist)

[Setup]
; One AppId for both architectures: installing one replaces the other
AppId={{683CA1D1-097B-47E4-B45B-FC77AAD8E3E0}
AppName={#AppName}
AppVersion={#AppVersion}
AppVerName={#AppName} {#AppVersion}
AppPublisher=Kingfishera
VersionInfoVersion={#AppVersion}
VersionInfoProductName={#AppName}
VersionInfoDescription={#AppName} {#ArchName} Setup
DefaultDirName={autopf}\{#AppName}
DisableProgramGroupPage=yes
UninstallDisplayName={#AppName}
UninstallDisplayIcon={app}\bin\{#ViewerExe}
LicenseFile={#RepoDir}LICENSE
OutputDir={#OutputDir}
OutputBaseFilename=SCESS-{#AppVersion}-{#Arch}-Setup
Compression=lzma2/max
SolidCompression=yes
; Administrator: the Visual C++ Redistributable and the PATH are machine wide
PrivilegesRequired=admin
ChangesEnvironment=yes
#if Arch == "arm64"
ArchitecturesAllowed=arm64
ArchitecturesInstallIn64BitMode=arm64
#else
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
#endif
MinVersion=10.0.17763
CloseApplications=yes

; ---- Theme: the teal of the icon, in Windows' light or dark mode ----------------------------------
WizardStyle=modern dynamic windows11
SetupIconFile={#RepoDir}Assets\Icon\SCESS.ico
WizardImageFile=WizardImage-202x386.png,WizardImage-269x515.png,WizardImage-336x643.png,WizardImage-403x772.png,WizardImage-430x824.png,WizardImage-534x1022.png
WizardImageBackColor=#031314
WizardSmallImageFile=WizardSmallImage-58.png,WizardSmallImage-77.png,WizardSmallImage-97.png,WizardSmallImage-116.png,WizardSmallImage-124.png,WizardSmallImage-159.png
WizardBackColor=#f3f9f8
WizardBackColorDynamicDark=#0b1a1b
WizardSmallImageBackColor=#f3f9f8
WizardSmallImageBackColorDynamicDark=#0b1a1b
; Inno Setup skips the Welcome page by default: show it, with the wizard image
DisableWelcomePage=no

[Messages]
WelcomeLabel2=This will install [name/ver] ({#ArchName}), {#AppLongName}, on your computer.%n%nHartree-Fock, DFT, correlated and relativistic calculations: from the command line with SCESS, or in the ViewerSCESS molecular viewer.%n%nThe viewer renders with your computer's own graphics driver (OpenGL 4.1 or Vulkan 1.3).
BeveledLabel={#AppName} {#AppVersion} · {#ArchName}

[Tasks]
Name: desktopicon; Description: "{cm:CreateDesktopIcon}"; GroupDescription: "{cm:AdditionalIcons}"; Flags: unchecked
Name: addtopath; Description: "Add the SCESS command line program to the PATH"; GroupDescription: "Command line:"; Flags: unchecked

[Files]
Source: "{#StageDir}\*"; DestDir: "{app}"; Flags: ignoreversion recursesubdirs createallsubdirs
; Run by PrepareToInstall below when needed, never installed
Source: "{#VCRedist}"; Flags: dontcopy

[InstallDelete]
; Mesa's DLLs are never installed, but remove any left in bin by hand
Type: files; Name: "{app}\bin\opengl32.dll"

[Icons]
Name: "{autoprograms}\{#AppName}"; Filename: "{app}\bin\{#ViewerExe}"; WorkingDir: "{app}\bin"; Comment: "{#AppLongName}"
Name: "{autodesktop}\{#AppName}"; Filename: "{app}\bin\{#ViewerExe}"; WorkingDir: "{app}\bin"; Tasks: desktopicon

[Run]
Filename: "{app}\bin\{#ViewerExe}"; WorkingDir: "{app}\bin"; Description: "{cm:LaunchProgram,{#AppName}}"; Flags: nowait postinstall skipifsilent

[Code]
const
  PF_AVX2_INSTRUCTIONS_AVAILABLE = 40;
  VCRuntimeKey = 'SOFTWARE\Microsoft\VisualStudio\14.0\VC\Runtimes\{#Arch}';
  EnvironmentKey = 'SYSTEM\CurrentControlSet\Control\Session Manager\Environment';

var
  RedistPage: TOutputMarqueeProgressWizardPage;
  RedistNeedsRestart: Boolean;

function IsProcessorFeaturePresent(ProcessorFeature: DWORD): Boolean;
  external 'IsProcessorFeaturePresent@kernel32.dll stdcall';

// The installed Visual C++ runtime for {#Arch}, from the key its redistributable writes
function ReadVCRuntimeVersion(RootKey: Integer; var Version: Int64): Boolean;
var
  Installed, Major, Minor, Bld, Rbld: Cardinal;
begin
  Result := RegQueryDWordValue(RootKey, VCRuntimeKey, 'Installed', Installed) and (Installed = 1) and
            RegQueryDWordValue(RootKey, VCRuntimeKey, 'Major', Major) and
            RegQueryDWordValue(RootKey, VCRuntimeKey, 'Minor', Minor) and
            RegQueryDWordValue(RootKey, VCRuntimeKey, 'Bld', Bld);
  if Result then
  begin
    if not RegQueryDWordValue(RootKey, VCRuntimeKey, 'Rbld', Rbld) then
      Rbld := 0;
    Version := PackVersionComponents(Major, Minor, Bld, Rbld);
  end;
end;

function VCRuntimeNeeded: Boolean;
var
  Installed, Required: Int64;
begin
  if not StrToVersion('{#VCRedistVersion}', Required) then
    RaiseException('Bad Visual C++ Redistributable version {#VCRedistVersion}');
  if ReadVCRuntimeVersion(HKLM64, Installed) or ReadVCRuntimeVersion(HKLM32, Installed) then
    Result := ComparePackedVersion(Installed, Required) < 0
  else
    Result := True;
  Log(Format('Visual C++ runtime ({#Arch}) needed: %d (bundled {#VCRedistVersion})', [Ord(Result)]));
end;

function InitializeSetup: Boolean;
begin
  Result := True;
#if Arch == "x64"
  // The x64 build uses AVX2 (Haswell, Excavator or later). Windows on Arm emulates it.
  if not IsArm64 and not IsProcessorFeaturePresent(PF_AVX2_INSTRUCTIONS_AVAILABLE) then
    Result := SuppressibleMsgBox('This version of {#AppName} needs a processor with AVX2 ' +
      '(Intel Haswell, AMD Excavator or later), which Windows does not report on this computer.' + #13#10#13#10 +
      'Install anyway?', mbError, MB_YESNO or MB_DEFBUTTON2, IDNO) = IDYES;
  if not Result then
    Exit;
#endif
  // No software renderer is installed: the viewer needs a GPU driver, which also installs the
  // Vulkan loader. The command line program runs without one.
  if not FileExists(ExpandConstant('{sys}\vulkan-1.dll')) then
    Result := SuppressibleMsgBox('The SCESS viewer renders with your graphics driver, but no Vulkan driver ' +
      'was found (vulkan-1.dll is missing), so the viewer will not start until one is installed. The ' +
      'SCESS command line program does not need it.' + #13#10#13#10 +
      'Install the latest graphics driver from your computer''s or graphics card''s manufacturer.' + #13#10#13#10 +
      'Install {#AppName} anyway?', mbInformation, MB_YESNO, IDYES) = IDYES;
end;

procedure InitializeWizard;
begin
  RedistPage := CreateOutputMarqueeProgressPage('Installing the Microsoft Visual C++ Redistributable',
    '{#AppName} needs the Visual C++ runtime libraries {#VCRedistVersion} or later.');
end;

// Installs the Visual C++ runtime first, when it is missing or older than the one SCESS was built with
function PrepareToInstall(var NeedsRestart: Boolean): String;
var
  ResultCode: Integer;
begin
  Result := '';
  if not VCRuntimeNeeded then
    Exit;
  RedistPage.SetText('Installing the Microsoft Visual C++ Redistributable ({#ArchName})...', '');
  RedistPage.Show;
  try
    RedistPage.Animate;
    ExtractTemporaryFile('{#VCRedistName}');
    if not Exec(ExpandConstant('{tmp}\{#VCRedistName}'), '/install /quiet /norestart', '',
                SW_HIDE, ewWaitUntilTerminated, ResultCode) then
      Result := 'The Microsoft Visual C++ Redistributable could not be started: ' + SysErrorMessage(ResultCode)
    else
    begin
      Log(Format('{#VCRedistName} exited with %d', [ResultCode]));
      case ResultCode of
        0, 1638: ; // Installed, or a newer version already is
        1641, 3010: RedistNeedsRestart := True;
      else
        Result := Format('The Microsoft Visual C++ Redistributable failed to install (error %d).', [ResultCode]);
      end;
    end;
  finally
    RedistPage.Hide;
  end;
end;

function NeedRestart: Boolean;
begin
  Result := RedistNeedsRestart;
end;

// ---- The machine's PATH ----------------------------------------------------------------------------

function PathContains(Paths, Dir: String): Boolean;
begin
  Result := Pos(';' + Uppercase(Dir) + ';', ';' + Uppercase(Paths) + ';') > 0;
end;

procedure AddToPath(Dir: String);
var
  Paths: String;
begin
  if not RegQueryStringValue(HKLM, EnvironmentKey, 'Path', Paths) then
    Paths := '';
  if PathContains(Paths, Dir) then
    Exit;
  if (Paths <> '') and (Paths[Length(Paths)] <> ';') then
    Paths := Paths + ';';
  if RegWriteExpandStringValue(HKLM, EnvironmentKey, 'Path', Paths + Dir) then
    Log('Added ' + Dir + ' to the PATH');
end;

procedure RemoveFromPath(Dir: String);
var
  Paths: String;
  P: Integer;
begin
  if not RegQueryStringValue(HKLM, EnvironmentKey, 'Path', Paths) or not PathContains(Paths, Dir) then
    Exit;
  Paths := ';' + Paths + ';';
  P := Pos(';' + Uppercase(Dir) + ';', Uppercase(Paths));
  Delete(Paths, P, Length(Dir) + 1);
  Paths := Copy(Paths, 2, Length(Paths) - 2);
  if RegWriteExpandStringValue(HKLM, EnvironmentKey, 'Path', Paths) then
    Log('Removed ' + Dir + ' from the PATH');
end;

procedure CurStepChanged(CurStep: TSetupStep);
begin
  if CurStep = ssPostInstall then
    if WizardIsTaskSelected('addtopath') then
      AddToPath(ExpandConstant('{app}\bin'))
    else
      RemoveFromPath(ExpandConstant('{app}\bin'));
end;

procedure CurUninstallStepChanged(CurUninstallStep: TUninstallStep);
begin
  if CurUninstallStep = usPostUninstall then
    RemoveFromPath(ExpandConstant('{app}\bin'));
end;
