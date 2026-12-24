# T1.2 基因组解压与质控脚本
# 功能：解压 data/01_raw/genomes 下全部 gz，用 seqkit 统计并生成质控表
param(
  [string]$Root
)
if (-not $Root) {
  if ($env:PANPATH_ROOT) { $Root = $env:PANPATH_ROOT }
  else { $Root = (Resolve-Path (Join-Path $PSScriptRoot "..\..")).Path }
}
$raw = Join-Path $Root "data\01_raw\genomes"
$interim = Join-Path $Root "data\02_interim"
$qc = @()

foreach ($d in Get-ChildItem $raw -Directory) {
  # 解压（保留原始 gz）
  foreach ($gz in Get-ChildItem $d -Filter *.gz) {
    $out = Join-Path $d ($gz.BaseName)  # 去掉 .gz
    if (-not (Test-Path $out)) {
      # 优先用 seqkit 解压，回退到 .NET Gzip
      if (Get-Command seqkit -ErrorAction SilentlyContinue) {
        & seqkit seq -u $gz.FullName -o $out
      } else {
        $in = [IO.File]::OpenRead($gz.FullName)
        $gzo = New-Object IO.Compression.GzipStream($in, [IO.Compression.CompressionMode]::Decompress)
        $writer = [IO.File]::Create($out)
        $gzo.CopyTo($writer); $writer.Close(); $gzo.Close(); $in.Close()
      }
    }
  }
  $fna = Get-ChildItem $d -Filter *_genomic.fna | Select-Object -First 1
  $faa = Get-ChildItem $d -Filter *_protein.faa | Select-Object -First 1
  $gff = Get-ChildItem $d -Filter *_genomic.gff | Select-Object -First 1
  $row = [ordered]@{ accession = $d.Name; fna = $false; faa = $false; gff = $false
    bp = $null; nseq = $null; nprotein = $null }
  if ($fna) {
    $row.fna = $true
    if (Get-Command seqkit -ErrorAction SilentlyContinue) {
      $stats = & seqkit stats -T $fna.FullName | ConvertFrom-Csv -Delimiter "`t"
      $row.bp = $stats.num_seqs * 0 + $stats.sum_len
      $row.nseq = $stats.num_seqs
    }
  }
  if ($faa) {
    $row.faa = $true
    if (Get-Command seqkit -ErrorAction SilentlyContinue) {
      $s2 = & seqkit stats -T $faa.FullName | ConvertFrom-Csv -Delimiter "`t"
      $row.nprotein = $s2.num_seqs
    }
  }
  if ($gff) { $row.gff = $true }
  $qc += [pscustomobject]$row
}
$qcPath = Join-Path $interim "qc_table.csv"
$qc | Export-Csv $qcPath -NoTypeInformation -Encoding utf8
"质控表已生成: $qcPath"
$qc | Format-Table -AutoSize
