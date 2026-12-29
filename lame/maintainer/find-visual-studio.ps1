<#
.SYNOPSIS
  Finds Visual Studio for the other scripts in this folder.

.DESCRIPTION
  Not a script to run by itself. A script loads it with

    . (Join-Path $PSScriptRoot "find-visual-studio.ps1")

  and then calls one of the two functions.
#>

# Returns the folder of the newest Visual Studio that has the component
# $requires, or $null. An empty $requires accepts every installation.
function Find-NewestVs([string]$requires) {
	$vswhere = Join-Path ${env:ProgramFiles(x86)} "Microsoft Visual Studio\Installer\vswhere.exe"
	if (-not (Test-Path $vswhere)) { return $null }
	$query = @("-latest", "-products", "*", "-property", "installationPath")
	if ($requires) { $query += @("-requires", $requires) }
	return (& $vswhere @query 2>$null | Select-Object -First 1)
}

# Returns the folder of a Visual Studio with the C++ compiler: $vsPath if it is
# given, else the newest one, else the one of the developer prompt. Throws if
# there is none.
function Find-VsInstall([string]$vsPath) {
	if ($vsPath) {
		if (Test-Path (Join-Path $vsPath "VC\Auxiliary\Build\vcvarsall.bat")) { return $vsPath }
		throw "-VsPath '$vsPath' has no VC\Auxiliary\Build\vcvarsall.bat."
	}
	$newest = Find-NewestVs "Microsoft.VisualStudio.Component.VC.Tools.x86.x64"
	if ($newest) { return $newest }
	if ($env:VCINSTALLDIR) {
		# VCINSTALLDIR is <install>\VC\ ; go up one level
		return (Split-Path -Parent $env:VCINSTALLDIR.TrimEnd('\'))
	}
	throw @"
Could not locate Visual Studio. Provide one of:
  -VsPath <install path>                 (e.g. E:\VisualStudio\2026\BuildTools)
  a machine with vswhere.exe installed   (standard with VS 2017+)
  a Developer Command Prompt (VCINSTALLDIR set)
"@
}
