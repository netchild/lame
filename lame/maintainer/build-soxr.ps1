<#
.SYNOPSIS
  Build libsoxr as the static libraries the Visual Studio and nmake builds of
  LAME link, from a source tree you have already unpacked.

.DESCRIPTION
  LAME resamples with libsoxr and links it statically on Windows. This script
  builds libsoxr 0.1.3 with the Visual Studio compiler, once per platform and
  configuration, runs libsoxr's own tests, and installs the result where the
  build looks for it:

    vc_solution\soxr\<Platform>\include\soxr.h
    vc_solution\soxr\<Platform>\lib\soxr.lib    Release, static runtime (/MT)
    vc_solution\soxr\<Platform>\lib\soxrd.lib   Debug, static runtime (/MTd)

  The libraries are compiled with the hardening LAME itself uses (/guard:cf,
  and /guard:ehcont on x64). OpenMP and the libsamplerate-like interface are
  off; LAME needs neither. After each build, the script checks that the
  library asks for the runtime its configuration needs.

  Nothing is downloaded. Unpack the libsoxr source release
  (soxr-0.1.3-Source.tar.xz, https://sourceforge.net/projects/soxr/files/)
  and pass the folder that holds its CMakeLists.txt. CMake and Ninja are the
  ones Visual Studio installs.

.PARAMETER Source
  The unpacked libsoxr source, the folder that holds CMakeLists.txt.
.PARAMETER Dest
  The vc_solution folder. Default: the vc_solution beside this script's parent.
.PARAMETER Platform
  Platforms to build, comma-separated (default "Win32,x64").
.PARAMETER Work
  Folder for the intermediate build trees. Default: a new folder in the
  temporary directory, removed afterwards.
.PARAMETER VsPath
  Visual Studio installation to use (overrides autodetection).
#>
[CmdletBinding()]
param(
	[Parameter(Mandatory = $true)][string]$Source,
	[string]$Dest,
	[string]$Platform = "Win32,x64",
	[string]$Work,
	[string]$VsPath
)

$ErrorActionPreference = "Stop"

function Fail($msg) { Write-Error $msg; exit 1 }

$Source = (Resolve-Path $Source).Path
if (-not (Test-Path (Join-Path $Source "src\soxr.h"))) {
	Fail "'$Source' is not a libsoxr source tree: no src\soxr.h."
}
if (-not $Dest) { $Dest = Join-Path (Split-Path -Parent $PSScriptRoot) "vc_solution" }
$Dest = (Resolve-Path $Dest).Path

# --- locate Visual Studio, CMake and Ninja ----------------------------------

function Find-VsInstall {
	if ($VsPath) {
		if (Test-Path (Join-Path $VsPath "VC\Auxiliary\Build\vcvarsall.bat")) { return $VsPath }
		Fail "-VsPath '$VsPath' has no VC\Auxiliary\Build\vcvarsall.bat."
	}
	$vswhere = Join-Path ${env:ProgramFiles(x86)} "Microsoft Visual Studio\Installer\vswhere.exe"
	if (Test-Path $vswhere) {
		$p = & $vswhere -latest -products * `
			-requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 `
			-property installationPath 2>$null | Select-Object -First 1
		if ($p) { return $p }
	}
	Fail "Could not locate Visual Studio; pass -VsPath <install path>."
}

$vs     = Find-VsInstall
$vcvars = Join-Path $vs "VC\Auxiliary\Build\vcvarsall.bat"
$cmDir  = Join-Path $vs "Common7\IDE\CommonExtensions\Microsoft\CMake"
$cmake  = Join-Path $cmDir "CMake\bin\cmake.exe"
$ctest  = Join-Path $cmDir "CMake\bin\ctest.exe"
$ninja  = Join-Path $cmDir "Ninja\ninja.exe"
foreach ($tool in @($cmake, $ctest, $ninja)) {
	if (-not (Test-Path $tool)) {
		Fail "'$tool' not found: install the Visual Studio component 'C++ CMake tools for Windows'."
	}
}

$ownWork = -not $Work
if ($ownWork) { $Work = Join-Path ([IO.Path]::GetTempPath()) ("lame_soxr_" + [guid]::NewGuid()) }
New-Item -ItemType Directory -Force $Work | Out-Null
$Work = (Resolve-Path $Work).Path

# --- build ------------------------------------------------------------------

# Each build runs in one cmd.exe session, because vcvarsall.bat sets up the
# compiler in the environment of the shell that calls it.
function Build-One($plat, $config) {
	$arch = if ($plat -ieq "Win32") { "x86" } else { "x64" }
	$cflags  = "/guard:cf"
	$ldflags = "/guard:cf"
	if ($arch -eq "x64") {
		$cflags  = "/guard:cf /guard:ehcont"
		$ldflags = "/guard:cf /CETCOMPAT"
	}
	$build  = Join-Path $Work "$plat-$config"
	$prefix = Join-Path $Dest "soxr\$plat"
	$script = Join-Path $Work "build-$plat-$config.cmd"
	# CMAKE_POLICY_VERSION_MINIMUM lets a current CMake read libsoxr's
	# CMakeLists.txt, which asks for a version it no longer supports. That
	# also keeps the old runtime selection, which BUILD_SHARED_RUNTIME=OFF
	# relies on to turn /MD into /MT. The Debug library gets the suffix d.
	@(
		"@echo off"
		"call `"$vcvars`" $arch >nul || exit /b 1"
		"set CFLAGS=$cflags"
		"set LDFLAGS=$ldflags"
		"`"$cmake`" --fresh -G Ninja -S `"$Source`" -B `"$build`" -DCMAKE_MAKE_PROGRAM=`"$ninja`" -DCMAKE_BUILD_TYPE=$config -DCMAKE_DEBUG_POSTFIX=d -DCMAKE_POLICY_VERSION_MINIMUM=3.5 -DCMAKE_INSTALL_PREFIX=`"$prefix`" -DBUILD_SHARED_LIBS=OFF -DBUILD_SHARED_RUNTIME=OFF -DWITH_OPENMP=OFF -DWITH_LSR_BINDINGS=OFF -DBUILD_TESTS=ON || exit /b 2"
		"`"$ninja`" -C `"$build`" || exit /b 3"
		"cd /d `"$build`""
		"`"$ctest`" --output-on-failure || exit /b 4"
		"`"$cmake`" --install . || exit /b 5"
		"exit /b 0"
	) -join "`r`n" | Set-Content -Encoding ASCII $script
	Write-Host "==== libsoxr $plat $config"
	& cmd /c "`"$script`""
	if ($LASTEXITCODE -ne 0) { Fail "libsoxr $plat $config failed at step $LASTEXITCODE (1 environment, 2 configure, 3 build, 4 tests, 5 install)." }

	# The runtime the library was compiled for is recorded in it as a default
	# library. A Release library must ask for libcmt, a Debug one for libcmtd;
	# anything else would make every LAME link of that configuration warn.
	$lib = Join-Path $prefix ("lib\" + $(if ($config -eq "Debug") { "soxrd.lib" } else { "soxr.lib" }))
	if (-not (Test-Path $lib)) { Fail "'$lib' was not installed." }
	$want = if ($config -eq "Debug") { "LIBCMTD" } else { "LIBCMT" }
	$dirs = & cmd /c "call `"$vcvars`" $arch >nul && dumpbin /nologo /directives `"$lib`""
	$found = @($dirs | Select-String -Pattern '/DEFAULTLIB:"?([A-Za-z]+)' -AllMatches |
		ForEach-Object { $_.Matches } | ForEach-Object { $_.Groups[1].Value.ToUpper() } |
		Where-Object { $_ -match '^(LIBCMT|LIBCMTD|MSVCRT|MSVCRTD)$' } | Sort-Object -Unique)
	if ($found.Count -ne 1 -or $found[0] -ne $want) {
		Fail "'$lib' asks for the runtime '$($found -join ', ')', not $want."
	}
	Write-Host "     $lib : runtime $want"
}

$plats = @($Platform.Split(",") | ForEach-Object { $_.Trim() } | Where-Object { $_ })
try {
	foreach ($p in $plats) {
		if ($p -ieq "x86") { $p = "Win32" }
		if ($p -notin @("Win32", "x64")) { Fail "unknown platform '$p': use Win32 or x64." }
		$target = Join-Path $Dest "soxr\$p"
		if (Test-Path $target) { Remove-Item -Recurse -Force $target }
		Build-One $p "Release"
		Build-One $p "Debug"
	}
} finally {
	if ($ownWork) { Remove-Item -Recurse -Force $Work -ErrorAction SilentlyContinue }
}
Write-Host ""
Write-Host "libsoxr is laid out under $(Join-Path $Dest 'soxr'). The Visual Studio"
Write-Host "solution and Makefile.MSVC use it by default; see README.vs.txt."
