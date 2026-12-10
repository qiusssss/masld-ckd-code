param([Parameter(ValueFromRemainingArguments=$true)][string[]]$AnalysisArgs)
$ErrorActionPreference = 'Stop'
$root = Split-Path -Parent $PSScriptRoot
Set-Location -LiteralPath $root
[Console]::OutputEncoding = New-Object System.Text.UTF8Encoding
$OutputEncoding = [Console]::OutputEncoding
$exitCode = 1
$transcriptStarted = $false
$keepAwake = $false
$mutex = $null
$ownsMutex = $false
$mayWriteProgress = $false
$progressLogRelative = ""
$runToken = [guid]::NewGuid().ToString("N")
$lastNativeDetail = ""
$windowsHost = [System.Environment]::OSVersion.Platform -eq [System.PlatformID]::Win32NT
function Test-ActiveRMarker([string]$MarkerFile) {
    if (!(Test-Path -LiteralPath $MarkerFile)) { return $false }
    $lines = @(Get-Content -LiteralPath $MarkerFile -ErrorAction SilentlyContinue)
    $pidLine = $lines | Where-Object { $_ -match '^pid=([0-9]+)$' } | Select-Object -First 1
    if (!$pidLine) { return $false }
    $ownerId = [int]($pidLine -replace '^pid=', '')
    $ownerProcess = Get-Process -Id $ownerId -ErrorAction SilentlyContinue
    if (!$ownerProcess -or $ownerProcess.ProcessName -notmatch '^R(script|term)?$') { return $false }
    $hostLine = $lines | Where-Object { $_ -match '^host=' } | Select-Object -First 1
    if ($hostLine -and $hostLine.Substring(5) -ne $env:COMPUTERNAME) { return $false }
    try {
        $writer = Get-CimInstance Win32_Process -Filter ("ProcessId=" + $ownerId) -ErrorAction Stop
        if ($writer.CommandLine) {
            $normalized = $writer.CommandLine.Replace('/', '\').ToLowerInvariant()
            return ($normalized.Contains($root.ToLowerInvariant() + '\') -and $normalized -match '(run_analysis|render_stage|install_offline)[.]R')
        }
    } catch {}
    return $true
}
function Write-PreparationProgress([string]$State, [string]$Stage, [string]$Detail='') {
    if (!$script:mayWriteProgress) { return }
    $title = if ($State -eq 'failed') { '启动或检查失败' } else { '正在自动准备分析' }
    $color = if ($State -eq 'failed') { '#a32626' } else { '#175fbb' }
    $safeStage = [System.Net.WebUtility]::HtmlEncode($Stage)
    $safeDetail = [System.Net.WebUtility]::HtmlEncode($Detail)
    $safeLog = [System.Net.WebUtility]::HtmlEncode($script:progressLogRelative)
    $logLink = if ($safeLog) { "<p><a href='$safeLog'>打开详细运行日志</a></p>" } else { '' }
    $time = [System.Net.WebUtility]::HtmlEncode((Get-Date).ToString('yyyy-MM-dd HH:mm:ss'))
    $html = @"
<!doctype html><html lang='zh-CN'><meta charset='utf-8'><meta http-equiv='refresh' content='5'>
<meta name='kailuan-page-owner' content='bootstrap'><meta name='kailuan-run-token' content='$script:runToken'>
<title>开滦分析进度</title><style>body{font:17px 'Segoe UI',sans-serif;max-width:1050px;margin:35px auto;padding:20px;color:#203344}h2{color:$color}pre{white-space:pre-wrap;overflow-wrap:anywhere;background:#f2f5f7;padding:18px}a{color:#175fbb}</style>
<h1>开滦分析进度</h1><h2>$title</h2><p>$safeStage</p><pre>$safeDetail</pre>$logLink
<p>更新时间：$time。此页面每5秒自动刷新。</p><p>VERIFY_FIRST.cmd 用于现场验证。START_ANALYSIS.cmd 用于正式运行。</p>
<p>出现错误时，请把此页面和日志发给研究负责人。已经完成的数据与模型缓存保留；修复后仍从同一入口重新启动。</p></html>
"@
    [System.IO.File]::WriteAllText((Join-Path $root 'PROGRESS.html'), $html, (New-Object System.Text.UTF8Encoding($false)))
}
function Get-CompatibleR {
    $candidates = New-Object 'System.Collections.Generic.List[string]'
    function Add-RHome([string]$HomePath) {
        if ($HomePath) {
            $candidates.Add((Join-Path $HomePath 'bin\Rscript.exe'))
            $candidates.Add((Join-Path $HomePath 'bin\x64\Rscript.exe'))
        }
    }
    foreach ($key in @('HKCU:\Software\R-core\R64','HKLM:\Software\R-core\R64','HKCU:\Software\R-core\R','HKLM:\Software\R-core\R')) {
        if ($windowsHost -and (Test-Path -LiteralPath $key)) {
            $entry = Get-ItemProperty -LiteralPath $key -ErrorAction SilentlyContinue
            Add-RHome $entry.InstallPath
            foreach ($versionKey in @(Get-ChildItem -LiteralPath $key -ErrorAction SilentlyContinue)) {
                $entry = Get-ItemProperty -LiteralPath $versionKey.PSPath -ErrorAction SilentlyContinue
                Add-RHome $entry.InstallPath
            }
        }
    }
    foreach ($command in @(Get-Command Rscript.exe -CommandType Application -All -ErrorAction SilentlyContinue)) { $candidates.Add($command.Source) }
    foreach ($base in @($env:ProgramFiles, ${env:ProgramW6432})) { if ($base) { Add-RHome (Join-Path $base 'R\R-4.5.3') } }
    if ($env:LOCALAPPDATA) { Add-RHome (Join-Path $env:LOCALAPPDATA 'Programs\R\R-4.5.3') }
    foreach ($candidate in @($candidates | Select-Object -Unique)) {
        if (!(Test-Path -LiteralPath $candidate -PathType Leaf)) { continue }
        $ErrorActionPreference = 'Continue'
        $probe = @(& $candidate --vanilla (Join-Path $PSScriptRoot 'probe_runtime.R') 2>&1)
        $probeExit = $LASTEXITCODE
        $ErrorActionPreference = 'Stop'
        if ($probeExit -eq 0 -and ($probe -join "`n") -match 'KAILUAN_COMPATIBLE_R_4[.]5[.]3_X64') { return $candidate }
    }
    return $null
}
function Invoke-RLogged([string]$Executable, [string]$ScriptFile, [string]$LogFile, [string[]]$ExtraArgs=@()) {
    $tail = New-Object 'System.Collections.Generic.List[string]'
    [System.IO.File]::WriteAllText($LogFile, '', (New-Object System.Text.UTF8Encoding($false)))
    $ErrorActionPreference = 'Continue'
    # A native process that cannot start does not update LASTEXITCODE. Do not
    # inherit a prior successful probe's zero and claim the analysis completed.
    $global:LASTEXITCODE = $null
    $launchFailure = $null
    try {
        & $Executable --vanilla $ScriptFile @ExtraArgs 2>&1 | ForEach-Object {
            $line = $_.ToString()
            Write-Host $line
            Add-Content -LiteralPath $LogFile -Value $line -Encoding UTF8
            $tail.Add($line)
            if ($tail.Count -gt 18) { $tail.RemoveAt(0) }
        }
    } catch { $launchFailure = $_.Exception.Message }
    $nativeExit = $global:LASTEXITCODE
    if ($launchFailure -or $null -eq $nativeExit) {
        $line = '无法启动R进程或获取退出码：' + $Executable
        if ($launchFailure) { $line += "`n" + $launchFailure }
        Write-Host $line
        Add-Content -LiteralPath $LogFile -Value $line -Encoding UTF8
        $tail.Add($line)
        $nativeExit = 1
    }
    $script:lastNativeDetail = $tail -join "`n"
    return [int]$nativeExit
}

try {
    $sha = [System.Security.Cryptography.SHA256]::Create()
    $rootHash = [BitConverter]::ToString($sha.ComputeHash([System.Text.Encoding]::UTF8.GetBytes($root.ToLowerInvariant()))).Replace('-', '')
    $sha.Dispose()
    $mutex = New-Object System.Threading.Mutex($false, ('Local\KailuanAnalysis_' + $rootHash))
    try { $ownsMutex = $mutex.WaitOne(0) } catch [System.Threading.AbandonedMutexException] { $ownsMutex = $true }
    if (!$ownsMutex) { throw '这个分析包已经在运行。请保留原来的运行窗口，不要重复启动；原有进度页未被覆盖。' }
    # Recover before touching the package library. A controller can die while
    # its stage child is still writing caches, so check both independent markers.
    $lockDir = Join-Path $root 'process_cx8\.analysis_lock'
    $processDir = Join-Path $root 'process_cx8'
    $markers = @((Join-Path $processDir '.active_setup.txt'), (Join-Path $processDir '.active_stage.txt'))
    if (Test-Path -LiteralPath $processDir) {
        $markers += @(Get-ChildItem -LiteralPath $processDir -Filter '.active_stage_*.txt' -File -Force | ForEach-Object { $_.FullName })
    }
    $existing = @($markers | Where-Object { Test-Path -LiteralPath $_ })
    if ((Test-Path -LiteralPath $lockDir) -or $existing.Count -gt 0) {
        $active = @($existing | Where-Object { Test-ActiveRMarker $_ })
        if ((Test-ActiveRMarker (Join-Path $lockDir 'owner.txt')) -or $active.Count -gt 0) {
            throw '上一次分析的R进程仍在运行。请查看原来的运行窗口与进度页。'
        }
        # Cover the very small process-start window before a child writes its
        # marker; full project paths distinguish unrelated R sessions.
        $liveWriters = @()
        try {
            $normalizedRoot = $root.Replace('/', '\').TrimEnd('\').ToLowerInvariant() + '\'
            $rProcesses = Get-CimInstance Win32_Process -Filter "Name='Rscript.exe' OR Name='Rterm.exe' OR Name='R.exe'" -ErrorAction Stop
            $liveWriters = @($rProcesses | Where-Object {
                $_.CommandLine -and $_.CommandLine.Replace('/', '\').ToLowerInvariant().Contains($normalizedRoot) -and
                $_.CommandLine -match '(run_analysis|render_stage|install_offline)[.]R'
            })
        } catch { Write-Host 'Process inventory unavailable; using host and PID markers for lock recovery.' }
        if ($liveWriters.Count -gt 0) { throw '本项目仍有R分析进程运行。请等待原任务结束或先关闭原运行窗口，再重新启动。' }
        if (Test-Path -LiteralPath $lockDir) { Remove-Item -LiteralPath $lockDir -Recurse -Force }
        foreach ($marker in $existing) { Remove-Item -LiteralPath $marker -Force }
        Write-Host 'Recovered stale run markers; completed caches remain available.'
    }
    $mayWriteProgress = $true
    Write-PreparationProgress 'running' '正在启动，接下来会自动完成环境和数据接口检查。'

    $logs = Join-Path $root 'process_cx8\run_logs'
    New-Item -Path $logs -ItemType Directory -Force | Out-Null
    $stamp = $runToken.Substring(0, 12)
    $log = Join-Path $logs ($stamp + '_bootstrap.log')
    $progressLogRelative = 'process_cx8/run_logs/' + [System.IO.Path]::GetFileName($log)
    Start-Transcript -Path $log -Force | Out-Null
    $transcriptStarted = $true
    if ($windowsHost) {
        try {
            Add-Type -Name Power -Namespace Kailuan -MemberDefinition @'
[System.Runtime.InteropServices.DllImport("kernel32.dll")]
public static extern uint SetThreadExecutionState(uint flags);
'@
            $keepAwake = [Kailuan.Power]::SetThreadExecutionState([uint32]2147483649) -ne 0
        } catch { $keepAwake = $false }
        if ($keepAwake) { Write-Host '夜间运行：已请求防止自动睡眠。可按 Win+L 锁屏，请保留运行窗口。' }
        else { Write-Warning 'Windows 未接受防睡眠请求。过夜前请核对接通电源时的睡眠设置。' }
    }
    Write-PreparationProgress 'running' '正在核验离线安装文件和R包，请保持运行窗口打开。'
    if ($windowsHost) {
        try { Invoke-Item -LiteralPath (Join-Path $root 'PROGRESS.html'); $env:KAILUAN_PROGRESS_OPENED='1' } catch { Write-Host '请手工打开 PROGRESS.html 查看状态。' }
    }
    $env:KAILUAN_RUN_TOKEN=$runToken
    if ($AnalysisArgs.Count -gt 1 -or ($AnalysisArgs.Count -eq 1 -and $AnalysisArgs[0] -notin @('--check','--preflight','--verify','--rehearse','--landmark','--help','-h'))) {
        throw 'Use START_ANALYSIS.cmd, START_ANALYSIS.cmd --check, or START_ANALYSIS.cmd --preflight.'
    }

    $drive = Get-PSDrive -Name ([System.IO.Path]::GetPathRoot($root).TrimEnd([char[]]'\:')) -ErrorAction SilentlyContinue
    if ($drive -and $null -ne $drive.Free) { Write-Host ('Project drive free GiB: ' + [math]::Round($drive.Free / 1GB,1)) }
    $manifest = Join-Path $root 'PROGRAM_SHA256.txt'
    foreach ($line in (Get-Content -LiteralPath $manifest -Encoding UTF8)) {
        if ($line -notmatch '^([a-f0-9]{64})  (.+)$') { throw 'Invalid program manifest' }
        $expected = $Matches[1]
        $target = Join-Path $root $Matches[2]
        if ((Get-FileHash -LiteralPath $target -Algorithm SHA256).Hash.ToLowerInvariant() -ne $expected) { if ($Matches[2] -like 'code/*' -or $Matches[2] -eq 'KAILUAN_SETTINGS.R') { Write-Warning ('Locally edited analysis file: ' + $target) }
            else { throw ('Program checksum failed: ' + $target) } }
    }
    Write-Host 'Kailuan analysis: offline environment preparation'
    Write-Host ('Bundle: ' + $root)
    # Verify installer, Pandoc and every zip before executing or extracting.
    $assetRows = Import-Csv -LiteralPath (Join-Path $root 'runtime\manifest.csv')
    $packageRows = Import-Csv -LiteralPath (Join-Path $root 'offline_packages\manifest.csv')
    foreach ($row in $assetRows) {
        $file = Join-Path $root $row.File
        if (!(Test-Path -LiteralPath $file)) { throw ('Missing bundled file: ' + $file) }
        if ((Get-FileHash -LiteralPath $file -Algorithm SHA256).Hash.ToLowerInvariant() -ne $row.SHA256) { throw ('SHA256 failed: ' + $file) }
    }
    foreach ($row in $packageRows) {
        $file = Join-Path (Join-Path $root 'offline_packages') $row.File
        if (!(Test-Path -LiteralPath $file)) { throw ('Missing bundled package: ' + $file) }
        if ((Get-FileHash -LiteralPath $file -Algorithm SHA256).Hash.ToLowerInvariant() -ne $row.SHA256) { throw ('SHA256 failed: ' + $file) }
    }
    Write-Host ('Integrity verified: ' + $packageRows.Count + ' Windows packages and runtime files.')
    Write-PreparationProgress 'running' '正在自动寻找已有的兼容R（64位 R 4.5.3）。'
    $rscript = Get-CompatibleR
    if ($rscript) {
        Write-Host ('使用电脑已有的兼容R：' + $rscript)
    } else {
        Write-PreparationProgress 'running' '未发现完全兼容的R，正在准备包内独立R；不会替换电脑已有的R。'

        $rHome = Join-Path $root 'runtime\R-4.5.3'
        $rscript = Join-Path $rHome 'bin\Rscript.exe'
        $rReady = Join-Path $rHome '.kailuan_install_complete'
        $rArchiveHash = ($assetRows | Where-Object { $_.File -eq 'runtime/R-4.5.3-win.exe' }).SHA256
        $rReadyHash = if (Test-Path -LiteralPath $rReady) { (Get-Content -LiteralPath $rReady -Raw).Trim() } else { '' }
        if (!(Test-Path -LiteralPath $rscript) -or $rReadyHash -ne $rArchiveHash) {
            if (Test-Path -LiteralPath $rReady) { Remove-Item -LiteralPath $rReady -Force }
            Write-Host 'Installing the bundled R 4.5.3 (first run only; no internet needed)...'
            $installer = Join-Path $root 'runtime\R-4.5.3-win.exe'
            $installerLog = Join-Path $logs 'R_install.log'
            $installerArgs = @('/VERYSILENT', '/SUPPRESSMSGBOXES', '/NORESTART', '/CURRENTUSER', '/SP-', '/TASKS=', ('/DIR="' + $rHome + '"'), ('/LOG="' + $installerLog + '"'))
            $proc = Start-Process -FilePath $installer -ArgumentList $installerArgs -Wait -PassThru
            if ($proc.ExitCode -ne 0) { throw ('R installation failed, code ' + $proc.ExitCode + '. See process_cx8\run_logs\R_install.log') }
            if (!(Test-Path -LiteralPath $rscript)) { throw 'Rscript.exe is unavailable after installation.' }
            Set-Content -LiteralPath $rReady -Value $rArchiveHash -Encoding ASCII
        }
        if (!(Test-Path -LiteralPath $rscript)) { throw 'Rscript.exe is unavailable after installation.' }
    }
    Set-Content -LiteralPath (Join-Path $logs 'selected_R.txt') -Value $rscript -Encoding UTF8
    Write-PreparationProgress 'running' '正在准备离线HTML报告工具。' ('本次使用的R：' + $rscript)
    $pandocDir = Join-Path $root 'runtime\pandoc'
    $pandocExe = Get-ChildItem -LiteralPath $pandocDir -Filter 'pandoc.exe' -Recurse -ErrorAction SilentlyContinue | Select-Object -First 1
    $pandocReady = Join-Path $pandocDir '.kailuan_extract_complete'
    $pandocArchiveHash = ($assetRows | Where-Object { $_.File -eq 'runtime/pandoc-3.6.4-windows-x86_64.zip' }).SHA256
    $pandocReadyHash = if (Test-Path -LiteralPath $pandocReady) { (Get-Content -LiteralPath $pandocReady -Raw).Trim() } else { '' }
    if (!$pandocExe -or $pandocReadyHash -ne $pandocArchiveHash) {
        if (Test-Path -LiteralPath $pandocReady) { Remove-Item -LiteralPath $pandocReady -Force }
        New-Item -Path $pandocDir -ItemType Directory -Force | Out-Null
        Expand-Archive -LiteralPath (Join-Path $root 'runtime\pandoc-3.6.4-windows-x86_64.zip') -DestinationPath $pandocDir -Force
        $pandocExe = Get-ChildItem -LiteralPath $pandocDir -Filter 'pandoc.exe' -Recurse | Select-Object -First 1
        if (!$pandocExe) { throw 'Bundled Pandoc executable was not found after extraction.' }
        Set-Content -LiteralPath $pandocReady -Value $pandocArchiveHash -Encoding ASCII
    }
    if (!$pandocExe) { throw 'Bundled Pandoc executable was not found.' }
    $library = Join-Path $root 'library_R453'
    New-Item -Path $library -ItemType Directory -Force | Out-Null
    $env:R_LIBS_USER = $library
    $env:R_LIBS_SITE = $library
    $env:RSTUDIO_PANDOC = $pandocExe.DirectoryName
    $env:PATH = $pandocExe.DirectoryName + ';' + $env:PATH
    $env:OMP_NUM_THREADS='1'; $env:OPENBLAS_NUM_THREADS='1'; $env:MKL_NUM_THREADS='1'
    $env:VECLIB_MAXIMUM_THREADS='1'; $env:BLIS_NUM_THREADS='1'; $env:RCPP_PARALLEL_NUM_THREADS='1'
    $setupLog = Join-Path $logs ($stamp + '_setup.log')
    $progressLogRelative = 'process_cx8/run_logs/' + [System.IO.Path]::GetFileName($setupLog)
    Write-PreparationProgress 'running' '正在自动安装/核验项目R包，并试读CSV、试生成HTML；无需手工检查。'
    $installExit = Invoke-RLogged $rscript (Join-Path $PSScriptRoot 'install_offline.R') $setupLog
    if ($installExit -ne 0) { throw ("离线环境准备失败，尚未开始正式分析。`n" + $lastNativeDetail) }
    $runnerLog = Join-Path $logs ($stamp + '_runner.log')
    $progressLogRelative = 'process_cx8/run_logs/' + [System.IO.Path]::GetFileName($runnerLog)
    $env:KAILUAN_BOOTSTRAP_LOG=$progressLogRelative
    Write-PreparationProgress 'running' '环境检查通过，正在按所选模式核验代码和数据接口。'
    $exitCode = Invoke-RLogged $rscript (Join-Path $root 'code\run_analysis.R') $runnerLog $AnalysisArgs
    if ($exitCode -eq 0) { Write-Host '本次所选模式已完成。请查看窗口中的模式和完成标记。' }
    else {
        $page = Get-Content -LiteralPath (Join-Path $root 'PROGRESS.html') -Raw -Encoding UTF8 -ErrorAction SilentlyContinue
        if (!$page -or $page -notmatch "name='kailuan-page-owner' content='runner'" -or $page -notmatch $runToken) {
            Write-PreparationProgress 'failed' 'R程序启动或语法检查失败，尚未完成正式分析。' $lastNativeDetail
        }
        Write-Host '分析已停止。具体原因和日志链接见 PROGRESS.html；已经完成的缓存保留。'
    }
} catch {
    $failure = $_.Exception.Message
    Write-Host ('ERROR: ' + $failure) -ForegroundColor Red
    if ($mayWriteProgress) {
        try { Write-PreparationProgress 'failed' '启动准备或自动检查未通过。请将本页及日志发给研究负责人。' $failure } catch { Write-Host '进度页无法写入，请保留运行窗口中的错误信息。' }
    }
    $exitCode = 1
} finally {
    if ($keepAwake) { [void][Kailuan.Power]::SetThreadExecutionState([uint32]2147483648) }
    if ($transcriptStarted) { Stop-Transcript | Out-Null }
    if ($ownsMutex -and $mutex) { $mutex.ReleaseMutex() }
    if ($mutex) { $mutex.Dispose() }
}
exit $exitCode
