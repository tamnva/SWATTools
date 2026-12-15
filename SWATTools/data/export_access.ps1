param([string]$Database, [string]$Directory)
$ErrorActionPreference = 'Stop'
$connection = New-Object System.Data.OleDb.OleDbConnection("Provider=Microsoft.Jet.OLEDB.4.0;Data Source=$Database;Mode=Read;")
$connection.Open()
try {
    $manifest = @()
    foreach ($entry in $connection.GetSchema("Tables").Rows) {
        if ($entry.TABLE_TYPE -ne 'TABLE') { continue }
        $name = $entry.TABLE_NAME
        $command = $connection.CreateCommand()
        $command.CommandText = "SELECT * FROM [" + $name.Replace(']', ']]') + "]"
        $table = New-Object System.Data.DataTable('row')
        $reader = $command.ExecuteReader()
        try { $table.Load($reader) } finally { $reader.Close() }
        $file = [string]$manifest.Count + ".xml"
        $table.WriteXml((Join-Path $Directory $file))
        $columns = foreach ($column in $table.Columns) {
            @{ name=$column.ColumnName; tag=[System.Xml.XmlConvert]::EncodeLocalName($column.ColumnName); type=$column.DataType.Name }
        }
        $manifest += @{ name=$name; file=$file; count=$table.Rows.Count; columns=@($columns) }
        $table.Dispose()
    }
    ConvertTo-Json -InputObject $manifest -Depth 5 | Set-Content (Join-Path $Directory 'schema.json') -Encoding UTF8
} finally { $connection.Close() }
