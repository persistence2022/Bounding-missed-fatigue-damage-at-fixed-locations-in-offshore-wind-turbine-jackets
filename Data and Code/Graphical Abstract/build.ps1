param([string]$OutputDirectory='',[string]$PythonExecutable='python',[string]$WorkDirectory='',[switch]$Preview)
$ErrorActionPreference='Stop'
Set-StrictMode -Version Latest
if(!$OutputDirectory){$OutputDirectory=Join-Path $PSScriptRoot 'reconstructed'}
if(!$WorkDirectory){$WorkDirectory=Join-Path ([System.IO.Path]::GetTempPath()) ('jacket-'+[guid]::NewGuid())}
$work=[System.IO.Directory]::CreateDirectory($WorkDirectory).FullName
$dest=[System.IO.Directory]::CreateDirectory($OutputDirectory).FullName
$stem=Join-Path $dest 'graphical_abstract_final'
if((Test-Path -LiteralPath "$stem.pptx") -or (Test-Path -LiteralPath "$stem.pdf")){throw 'Choose a fresh output folder'}
$specification=Join-Path $PSScriptRoot 'drawing_data.json'
$interval=Join-Path $PSScriptRoot 'interval.xml'
& $PythonExecutable -B -X utf8 (Join-Path $PSScriptRoot 'design.py') $interval $specification $work
if($LASTEXITCODE -ne 0){throw 'Check the data file and Python packages'}
$layout=Get-Content -Raw -Encoding utf8 -LiteralPath (Join-Path $work 'layout.json') | ConvertFrom-Json -Depth 50
function Get-PlatePart($ParentShape,$Label) {
    for($i=1;$i -le $ParentShape.GroupItems.Count;$i++){
        $s=$ParentShape.GroupItems.Item($i)
        if($s.Name -eq $Label){return $s}
    }
    throw "Missing part $Label"
}
function Set-FlowArrow($Part,[bool]$Double,[int]$Weight) {
    if($Part.Connector -ne -1){throw ('Connector required for '+$Part.Name)}
    $line=$Part.Line
    $line.Weight=[single]($Weight/100)
    $line.EndArrowheadStyle=2
    $line.EndArrowheadLength=2
    $line.EndArrowheadWidth=2
    if($Double){
        $line.BeginArrowheadStyle=2
        $line.BeginArrowheadLength=2
        $line.BeginArrowheadWidth=2
    }else{$line.BeginArrowheadStyle=1}
}
$wasOpen=@(Get-Process -Name POWERPNT -ErrorAction SilentlyContinue).Count -gt 0
$msExe=(Get-Item -LiteralPath 'Registry::HKEY_LOCAL_MACHINE\SOFTWARE\Microsoft\Windows\CurrentVersion\App Paths\POWERPNT.EXE').GetValue('')
if(!(Test-Path -LiteralPath $msExe) -or (Get-Item -LiteralPath $msExe).VersionInfo.ProductName -notlike '*Microsoft*'){
    throw 'Microsoft PowerPoint is required'
}
if(!$wasOpen){
    $launch=Start-Process -FilePath $msExe -ArgumentList '/AUTOMATION' -WindowStyle Hidden -PassThru
    [void]$launch.WaitForInputIdle(20000)
}
if(!('JournalPptActive' -as [type])){
    Add-Type -TypeDefinition @'
using System;
using System.Runtime.InteropServices;
public static class JournalPptActive {
    [DllImport("oleaut32.dll", PreserveSig=false)]
    private static extern void GetActiveObject(ref Guid clsid, IntPtr zero, [MarshalAs(UnmanagedType.IUnknown)] out object app);
    public static object Get(){
        Guid clsid=new Guid("91493441-5A91-11CF-8700-00AA0060263B");
        object app;
        GetActiveObject(ref clsid, IntPtr.Zero, out app);
        return app;
    }
}
'@
}
$app=$null
for($k=0;$k -lt 60;$k++){
    try{$app=[JournalPptActive]::Get();if($app -and $app.Name -like '*Microsoft PowerPoint*'){break}}catch{}
    Start-Sleep -Milliseconds 400
}
if(!$app -and (Get-Process -Name POWERPNT -ErrorAction SilentlyContinue)){
    $app=New-Object -ComObject PowerPoint.Application
}
if(!$app -or $app.Name -notlike '*Microsoft PowerPoint*'){throw 'No Microsoft PowerPoint session'}




$src=$null
$final=$null
$log=[ordered]@{start=[DateTimeOffset]::Now.ToString('o');application=$app.Name;build=(Get-Item -LiteralPath $msExe).VersionInfo.ProductVersion}
try{
    $src=$app.Presentations.Open((Join-Path $work 'layout.pptx'),-1,0,0)
    if($src.Slides.Count -ne 1){throw 'One slide is required'}
    $slide=$src.Slides.Item(1)
    $slide.Name='Fixed points on offshore wind turbine jackets'
    $slide.FollowMasterBackground=0
    $slide.Background.Fill.Solid()
    $slide.Background.Fill.ForeColor.RGB=16777215
    $head=$slide.Shapes.Item('Study and comparison conditions')
    $tail=$slide.Shapes.Item('Required number of fixed points')
    $depth=$slide.Shapes.Item('Water depth')
    Set-FlowArrow (Get-PlatePart $head 'Structure to damage') $false 207
    Set-FlowArrow (Get-PlatePart $head 'Damage to layout') $false 207
    Set-FlowArrow (Get-PlatePart $tail 'One precise setting replaces two') $false 320
    Set-FlowArrow (Get-PlatePart $depth 'Depth dimension') $true 114
    $head.AlternativeText='A 15 MW offshore wind turbine, damage evaluated dynamically and a design that retains 99.9 percent of the continuous annual peak.'
    $tail.AlternativeText='The minimum drops from six fixed points to five when the two integer settings at M36 are replaced by one centre at 356.6 degrees.'
    $callout=$slide.Shapes.Item('Missed annual damage')
    $fraction=Get-PlatePart $callout 'Fraction missed'
    $log.firstText=$fraction.TextFrame.TextRange.Text
    $fraction.TextFrame.TextRange.Font.Size=[single]38.4
    $fraction.TextFrame.TextRange.Font.Bold=-1
    $fraction.TextFrame.TextRange.Font.Name='Times New Roman'
    $callout.AlternativeText='All missed damage in the aligned air comparison arises from choosing the brace end.'
    $design=$slide.Shapes.Item('M36 setting precision')
    $design.AlternativeText='The shaded band is the necessary open interval for one M36 setting at an independent angular tolerance of one degree.'
    $plot=$slide.Shapes.Item('Annual damage by angle')
    $ch=$plot.Chart
    if($ch.SeriesCollection().Count -ne 6){throw 'The six plotted series are required'}
    $ch.HasLegend=$false
    $ch.HasTitle=$false
    $ch.ChartArea.Format.Line.Visible=0
    $ch.ChartArea.Format.Fill.Visible=0
    $ch.PlotArea.Format.Line.Visible=0
    $ch.PlotArea.Format.Fill.Visible=0
    $ch.SeriesCollection(3).Format.Line.Weight=[single]2.22
    $ch.SeriesCollection(4).Format.Line.Weight=[single]2.16
    $formula=$slide.Shapes.Item('Open interval for one M36 centre')
    if($formula.TextFrame2.TextRange.MathZones().Count -ne 1){throw 'Native formula required'}
    $formula.TextFrame.VerticalAnchor=3
    $formula.TextFrame.WordWrap=0
    $formula.AlternativeText='Necessary lower and upper bounds on the sole M36 centre.'
    $notes=$slide.NotesPage.Shapes.Placeholders.Item(2)
    if($notes.TextFrame.TextRange.Text -notlike '*Gaertner*'){throw 'Missing sources'}
    $notes.TextFrame.TextRange.Font.Name='Times New Roman'
    $notes.TextFrame.TextRange.Font.Size=[single]11.5
    $log.edits=@('Connectors','Background','Damage annotation','Chart series','Native equation alignment','Alt text','Source notes')
    $native=Join-Path $work 'native.pptx'
    $src.SaveCopyAs($native,24)
    $log.nativeHash=(Get-FileHash -LiteralPath $native -Algorithm SHA256).Hash
    & $PythonExecutable -B -X utf8 (Join-Path $PSScriptRoot 'finish.py') $native "$stem.pptx"
    if($LASTEXITCODE -ne 0){throw 'Final native object check failed'}
    $log.finalHash=(Get-FileHash -LiteralPath "$stem.pptx" -Algorithm SHA256).Hash
    $final=$app.Presentations.Open("$stem.pptx",-1,0,0)
    $f=$final.Slides.Item(1)
    $m=$f.Shapes.Item('Open interval for one M36 centre')
    $p=$f.Shapes.Item('Annual damage by angle')
    $c=$p.Chart
    $log.nativeEquations=$m.TextFrame2.TextRange.MathZones().Count
    $log.equation=$m.TextFrame2.TextRange.Text
    $log.chartSeries=$c.SeriesCollection().Count
    $log.chartType=$c.ChartType
    $log.linked=$c.ChartData.IsLinked
    $log.canvas=@($final.PageSetup.SlideWidth,$final.PageSetup.SlideHeight)
    $log.plotBounds=@($c.PlotArea.InsideLeft,$c.PlotArea.InsideTop,$c.PlotArea.InsideWidth,$c.PlotArea.InsideHeight)
    $log.topLevel=$f.Shapes.Count
    $log.notes=$f.NotesPage.Shapes.Placeholders.Item(2).TextFrame.TextRange.Text
    if($log.nativeEquations -ne 1 -or $log.chartSeries -ne 6 -or $log.linked -or $log.notes -notlike '*10.5194/wes-8-807-2023*'){throw 'Native content check failed after reopening'}

    $range=$final.PrintOptions.Ranges.Add(1,1)
    $final.ExportAsFixedFormat("$stem.pdf",2,2,0,1,1,0,$range,4,'',$false,$true,$false,$false,$false)
    $log.export='PowerPoint print-quality PDF, one slide, no duplicate accessibility layer'
    $log.pdfHash=(Get-FileHash -LiteralPath "$stem.pdf" -Algorithm SHA256).Hash
    if($Preview){
        $f.Export((Join-Path $work 'slide.png'),'PNG',2700,1080)
        $f.Export((Join-Path $work 'window.png'),'PNG',500,200)
    }
    $log.end=[DateTimeOffset]::Now.ToString('o')
    $log|ConvertTo-Json -Depth 10|Set-Content -LiteralPath (Join-Path $work 'PowerPoint.json') -Encoding utf8
    Write-Output ($app.Name+' '+$log.build+' | '+$log.chartSeries+' series | '+$log.nativeEquations+' equation')
    Write-Output (Get-Item -LiteralPath "$stem.pptx","$stem.pdf"|Select-Object Name,Length)
}finally{
    foreach($doc in @($final,$src)){
        if($null -ne $doc){
            try{$doc.Saved=-1;$doc.Close()}catch{Write-Verbose 'PowerPoint has released its document'}
        }
    }
    if(!$wasOpen){
        try{if($app.Presentations.Count -eq 0){$app.Quit()}}catch{Write-Verbose 'No session left to close'}
    }
    try{[void][Runtime.InteropServices.Marshal]::ReleaseComObject($app)}catch{Write-Verbose 'Application released'}
}
