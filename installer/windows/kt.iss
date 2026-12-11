; Inno Setup script for the Windows installer of kt. Built by .github/workflows/build.yml:
;   ISCC.exe /DAppVersion=0.6.0 /DNumVersion=0.6.0 /DSourceDir=<folder with kt.exe and the other files> /DOutputDir=<folder> kt.iss
; Per-user: no administrator rights. Installs to %LOCALAPPDATA%\Programs\kt, offers to add that folder to the
; user's PATH, makes a results folder in Documents, a Start-menu entry "kt" that opens the window (kt.exe gui)
; and an entry "kt command line" that opens a command window in the results folder.
; No OpenCL library is installed: kt finds the graphics driver's own one when it runs.

#ifndef AppVersion
  #error AppVersion must be given: /DAppVersion=x.y.z
#endif
#ifndef SourceDir
  #error SourceDir must be given: /DSourceDir=folder
#endif
#ifndef OutputDir
  #define OutputDir "."
#endif
; The file version must be numbers only: 0.6.0-beta.1 gives 0.6.0.
#ifndef NumVersion
  #define NumVersion AppVersion
#endif

[Setup]
; The AppId stays the same in every version, so a new version replaces the old one in place.
AppId={{6B1E4C2A-9D37-4F58-A0C2-3E7B95D1F468}
AppName=kt
AppVersion={#AppVersion}
AppVerName=kt {#AppVersion}
AppPublisher=Neon Sparks
AppPublisherURL=https://github.com/Neon-Sparks/kt-twin-prime-search
AppSupportURL=https://github.com/Neon-Sparks/kt-twin-prime-search/issues
AppUpdatesURL=https://github.com/Neon-Sparks/kt-twin-prime-search/releases
VersionInfoVersion={#NumVersion}
VersionInfoDescription=kt prime search setup
PrivilegesRequired=lowest
DefaultDirName={autopf}\kt
DefaultGroupName=kt
DisableProgramGroupPage=yes
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
ChangesEnvironment=yes
OutputDir={#OutputDir}
OutputBaseFilename=kt-{#AppVersion}-windows-x86_64-setup
Compression=lzma2
SolidCompression=yes
WizardStyle=modern
UninstallDisplayName=kt {#AppVersion}

[Tasks]
Name: "addtopath"; Description: "Add kt to my PATH, so that it runs in any command window"

[Files]
Source: "{#SourceDir}\*"; DestDir: "{app}"; Flags: ignoreversion recursesubdirs

[Dirs]
; The user's results are never removed by the uninstaller.
Name: "{userdocs}\kt-results"; Flags: uninsneveruninstall

[Icons]
; kt.exe is a console program: until a separate launcher exists, "kt" starts the window's server in a console
; window of its own, minimised. Closing that console ends the server; hunts started from the window go on.
Name: "{group}\kt"; Filename: "{app}\kt.exe"; Parameters: "gui"; WorkingDir: "{userdocs}\kt-results"; Comment: "The kt window: start and watch prime searches"; Flags: runminimized
Name: "{group}\kt command line"; Filename: "{cmd}"; Parameters: "/k ""{app}\welcome.cmd"""; WorkingDir: "{userdocs}\kt-results"; Comment: "A command window in the kt results folder"
Name: "{group}\kt user guide"; Filename: "{win}\notepad.exe"; Parameters: """{app}\USER_GUIDE.md"""
Name: "{group}\Uninstall kt"; Filename: "{uninstallexe}"

[Run]
Filename: "{app}\kt.exe"; Parameters: "gui"; WorkingDir: "{userdocs}\kt-results"; Description: "Open the kt window now"; Flags: postinstall nowait skipifsilent runminimized
Filename: "{cmd}"; Parameters: "/k ""{app}\welcome.cmd"""; WorkingDir: "{userdocs}\kt-results"; Description: "Open a kt command window now"; Flags: postinstall nowait skipifsilent unchecked

[Code]
const
  EnvKey = 'Environment';

{ True when Dir is one of the entries of the ';'-separated list Path (case ignored, a trailing '\' ignored). }
function PathHas(Path, Dir: string): Boolean;
var
  Rest, Item: string;
  P: Integer;
begin
  Result := False;
  Rest := Path + ';';
  while Rest <> '' do
  begin
    P := Pos(';', Rest);
    Item := RemoveBackslashUnlessRoot(Trim(Copy(Rest, 1, P - 1)));
    Rest := Copy(Rest, P + 1, Length(Rest));
    if CompareText(Item, RemoveBackslashUnlessRoot(Dir)) = 0 then
    begin
      Result := True;
      Exit;
    end;
  end;
end;

procedure AddToUserPath(Dir: string);
var
  Path: string;
begin
  if not RegQueryStringValue(HKEY_CURRENT_USER, EnvKey, 'Path', Path) then
    Path := '';
  if PathHas(Path, Dir) then
    Exit;
  if (Path <> '') and (Copy(Path, Length(Path), 1) <> ';') then
    Path := Path + ';';
  RegWriteExpandStringValue(HKEY_CURRENT_USER, EnvKey, 'Path', Path + Dir);
end;

procedure RemoveFromUserPath(Dir: string);
var
  Path, Rest, Item, Kept: string;
  P: Integer;
begin
  if not RegQueryStringValue(HKEY_CURRENT_USER, EnvKey, 'Path', Path) then
    Exit;
  if not PathHas(Path, Dir) then
    Exit;
  Kept := '';
  Rest := Path + ';';
  while Rest <> '' do
  begin
    P := Pos(';', Rest);
    Item := Copy(Rest, 1, P - 1);
    Rest := Copy(Rest, P + 1, Length(Rest));
    if (Trim(Item) <> '') and
       (CompareText(RemoveBackslashUnlessRoot(Trim(Item)), RemoveBackslashUnlessRoot(Dir)) <> 0) then
    begin
      if Kept <> '' then
        Kept := Kept + ';';
      Kept := Kept + Item;
    end;
  end;
  RegWriteExpandStringValue(HKEY_CURRENT_USER, EnvKey, 'Path', Kept);
end;

procedure CurStepChanged(CurStep: TSetupStep);
begin
  if (CurStep = ssPostInstall) and WizardIsTaskSelected('addtopath') then
    AddToUserPath(ExpandConstant('{app}'));
end;

procedure CurUninstallStepChanged(CurUninstallStep: TUninstallStep);
begin
  if CurUninstallStep = usPostUninstall then
    RemoveFromUserPath(ExpandConstant('{app}'));
end;
