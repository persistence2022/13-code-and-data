param([Parameter(Mandatory=$true)][string]$Case, [switch]$Control)
$ErrorActionPreference='Stop'
$taskRoot=$PSScriptRoot
$base=if($Control){$taskRoot}elseif($env:FE_BASELINE_ROOT){$env:FE_BASELINE_ROOT}else{$taskRoot}
$run=Join-Path $base ('runs\'+$Case)
$out=Join-Path $taskRoot ('thickness\'+$Case)
New-Item -ItemType Directory -Path $out -Force | Out-Null
$abaqusExe=if($env:ABAQUS_COMMAND){$env:ABAQUS_COMMAND}else{'abaqus'}
Set-Location -LiteralPath $taskRoot
& $abaqusExe python (Join-Path $taskRoot 'extract_thickness.py') --odb (Join-Path $run ($Case+'.odb')) --manifest (Join-Path $run 'model_manifest.json') --out $out *> (Join-Path $out 'extraction_console.log')
if($LASTEXITCODE -ne 0){throw 'Read-only thickness extraction failed; retain log.'}
Get-Content -LiteralPath (Join-Path $out 'thickness_extraction_receipt.json') -Raw
