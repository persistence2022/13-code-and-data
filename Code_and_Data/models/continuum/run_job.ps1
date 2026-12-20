param([Parameter(Mandatory=$true)][string]$Name)
$ErrorActionPreference='Stop'
$taskRoot=$PSScriptRoot
$jobRoot=Join-Path $taskRoot ('runs\'+$Name)
$abaqusExe=if($env:ABAQUS_COMMAND){$env:ABAQUS_COMMAND}else{'abaqus'}
if(!(Test-Path -LiteralPath (Join-Path $jobRoot 'bridge.inp'))){throw 'Missing input'}
Set-Location -LiteralPath $jobRoot
if(Test-Path -LiteralPath ($Name+'.odb')){throw 'Existing ODB retained; use a new run name.'}
$started=Get-Date
& $abaqusExe ('job='+$Name) input=bridge.inp cpus=2 'memory=2048 mb' scratch=scratch interactive *> solver_console.log
$solverExit=$LASTEXITCODE
$ended=Get-Date
$log=Get-Content -LiteralPath solver_console.log -Raw
$completed=$log.Contains('Abaqus JOB '+$Name+' COMPLETED')
$record=[ordered]@{name=$Name;started=$started.ToString('o');ended=$ended.ToString('o');wall_seconds=($ended-$started).TotalSeconds;cpus=2;memory_MB=2048;exit_code=$solverExit;solver_completed=$completed}
if($completed){
 Copy-Item -LiteralPath (Join-Path $taskRoot 'extract_bridge.py') -Destination extract_bridge.py
 & $abaqusExe python extract_bridge.py $Name *> extract_console.log
 $record['extract_exit_code']=$LASTEXITCODE
 $record['response_json_exists']=Test-Path -LiteralPath response_summary.json
}
$record|ConvertTo-Json -Depth 5|Set-Content -LiteralPath execution.json -Encoding utf8
$record|ConvertTo-Json -Depth 5
if(!$completed){throw 'Solver did not complete; retain all logs.'}
