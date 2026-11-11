; Inno Setup script for the JILFEMA Windows installer (built by .github/workflows/desktop.yml).
; Installs for the current user only (no administrator rights needed), with a desktop icon, a Start-menu entry
; "JILFEMA" (own window) and "JILFEMA (in web browser)", and an uninstaller.
#ifndef AppVersion
  #define AppVersion "1.0.0"
#endif

[Setup]
AppId={{6C1F2E0B-7A4B-4D7E-9C55-1A2B3C4D5E6F}
AppName=JILFEMA
AppVersion={#AppVersion}
AppPublisher=JILFEMA
DefaultDirName={localappdata}\Programs\JILFEMA
DefaultGroupName=JILFEMA
PrivilegesRequired=lowest
DisableProgramGroupPage=yes
OutputDir=..\dist
OutputBaseFilename=JILFEMA-Setup-{#AppVersion}
SetupIconFile=jilfema.ico
UninstallDisplayIcon={app}\JILFEMA.exe
Compression=lzma2/max
SolidCompression=yes
WizardStyle=modern
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible

[Tasks]
Name: "desktopicon"; Description: "Create a desktop icon"; GroupDescription: "Icons:"

[Files]
Source: "..\dist\JILFEMA\*"; DestDir: "{app}"; Flags: ignoreversion recursesubdirs createallsubdirs

[Icons]
Name: "{group}\JILFEMA"; Filename: "{app}\JILFEMA.exe"
Name: "{group}\JILFEMA (in web browser)"; Filename: "{app}\JILFEMA.exe"; Parameters: "--browser"
Name: "{group}\Uninstall JILFEMA"; Filename: "{uninstallexe}"
Name: "{autodesktop}\JILFEMA"; Filename: "{app}\JILFEMA.exe"; Tasks: desktopicon

[Run]
Filename: "{app}\JILFEMA.exe"; Description: "Start JILFEMA now"; Flags: nowait postinstall skipifsilent
