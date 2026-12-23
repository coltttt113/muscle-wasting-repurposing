param([string]$Cache = $env:BIOINFO_GEO_CACHE)
if (-not $Cache) { $Cache = Join-Path ([Environment]::GetFolderPath('MyDocuments')) 'geo_cache' }
$ErrorActionPreference = 'Stop'
$dest = Join-Path $PSScriptRoot 'platform_cache'
New-Item -ItemType Directory -Force $dest | Out-Null
$cols = @{
  GPL570='Gene Symbol'; GPL17692='gene_assignment'; GPL6480='GENE_SYMBOL'
  GPL6398='GENE_SYMBOL'; GPL11532='gene_assignment'; GPL4133='GENE_SYMBOL'
  GPL10558='Symbol'; GPL6244='gene_assignment'; GPL14871='GENE_ID'
  GPL6104='Symbol'; GPL6255='SYMBOL'; GPL17586='gene_assignment'
  GPL6884='Symbol'; GPL96='Gene Symbol'; GPL2700='GB_ACC'; GPL2507='GB_ACC'
}
foreach ($id in $cols.Keys) {
  $path = Join-Path $Cache ($id+'.soft.gz')
  $stream = [IO.File]::OpenRead($path)
  $magic1 = $stream.ReadByte(); $magic2 = $stream.ReadByte(); $stream.Position = 0
  $inputStream = $stream
  if ($magic1 -eq 31 -and $magic2 -eq 139) {
    $inputStream = [IO.Compression.GZipStream]::new($stream,[IO.Compression.CompressionMode]::Decompress)
  }
  $r = [IO.StreamReader]::new($inputStream)
  $w = [IO.StreamWriter]::new((Join-Path $dest ($id+'_compact.tsv')),$false,[Text.UTF8Encoding]::new($false))
  $on=$false; $count=0; $bad=0
  try {
    while (($line=$r.ReadLine()) -ne $null) {
      if ($line.StartsWith('!platform_table_begin')) { $on=$true; continue }
      if ($line.StartsWith('!platform_table_end')) { break }
      if (!$on) { continue }
      if ($count -eq 0) {
        $head=$line.Split("`t"); $i=[Array]::IndexOf($head,$cols[$id])
        if ($i -lt 0) { throw "Missing annotation column: $id" }
        $w.WriteLine("ID`t"+$cols[$id]); $count++; continue
      }
      $fields=$line.Split("`t")
      if ($fields.Length -le $i) { $bad++; continue }
      $w.WriteLine($fields[0]+"`t"+$fields[$i]); $count++
    }
    if ($count -lt 2 -or $bad -gt 0) { throw "Invalid platform table: $id rows=$count malformed=$bad" }
  } finally { $r.Dispose(); $w.Dispose() }
  Write-Output "$id $($count-1) probes"
}
