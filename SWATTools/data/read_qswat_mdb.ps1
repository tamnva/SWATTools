param(
    [Parameter(Mandatory=$true)][string]$Database,
    [Parameter(Mandatory=$true)][string]$Request,
    [Parameter(Mandatory=$true)][string]$Output
)

$ErrorActionPreference = 'Stop'
$ProgressPreference = 'SilentlyContinue'
$selection = Get-Content -LiteralPath $Request -Raw | ConvertFrom-Json
$connection = New-Object System.Data.OleDb.OleDbConnection("Provider=Microsoft.Jet.OLEDB.4.0;Data Source=$Database;Mode=Read;")
$connection.Open()
try {
    $result = @{}
    $tables = @('crop', 'urban', 'WGEN_user', 'fert', 'till', 'pest', 'OpSchedules',
                'bsnrng', 'subrng', 'rterng', 'hrurng', 'mgt1rng', 'gwrng',
                'ciorng', 'solrng', 'swqrng', 'pndrng', 'wusrng', 'wwqrng',
                'seprng', 'septwqrng')
    foreach ($table in $tables) {
        $command = $connection.CreateCommand()
        $command.CommandText = "SELECT * FROM [$table]"
        $reader = $command.ExecuteReader()
        $rows = New-Object System.Collections.ArrayList
        try {
            while ($reader.Read()) {
                $row = @{}
                for ($i = 0; $i -lt $reader.FieldCount; $i++) {
                    $value = $reader.GetValue($i)
                    $row[$reader.GetName($i)] = if ($value -is [DBNull]) { $null } else { $value }
                }
                [void]$rows.Add($row)
            }
        } finally { $reader.Close() }
        $result[$table] = @($rows.ToArray())
    }
    $soils = New-Object System.Collections.ArrayList
    foreach ($name in $selection.soils) {
        $command = $connection.CreateCommand()
        $command.CommandText = 'SELECT * FROM [usersoil] WHERE [SNAM] = ?'
        [void]$command.Parameters.AddWithValue('@p1', [string]$name)
        $reader = $command.ExecuteReader()
        try {
            while ($reader.Read()) {
                $row = @{}
                for ($i = 0; $i -lt $reader.FieldCount; $i++) {
                    $value = $reader.GetValue($i)
                    $row[$reader.GetName($i)] = if ($value -is [DBNull]) { $null } else { $value }
                }
                [void]$soils.Add($row)
            }
        } finally { $reader.Close() }
    }
    $result['usersoil'] = @($soils.ToArray())
    $json = ConvertTo-Json -InputObject $result -Depth 5 -Compress
    [System.IO.File]::WriteAllText($Output, $json, [System.Text.Encoding]::UTF8)
} finally {
    $connection.Close()
}
