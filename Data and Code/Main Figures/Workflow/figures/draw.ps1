param([string]$OutputDirectory='',[string]$PythonExecutable='python',[string]$WorkDirectory='',[switch]$Preview)
$ErrorActionPreference='Stop'
Set-StrictMode -Version Latest
if(!$OutputDirectory){$OutputDirectory=Join-Path $PSScriptRoot 'reconstructed'}
if(!$WorkDirectory){$WorkDirectory=Join-Path ([System.IO.Path]::GetTempPath()) ('jacket-'+[guid]::NewGuid())}
$work=[System.IO.Directory]::CreateDirectory($WorkDirectory).FullName
$dest=[System.IO.Directory]::CreateDirectory($OutputDirectory).FullName
$stem=Join-Path $dest 'Figure_1_Methodology'
if((Test-Path -LiteralPath "$stem.pptx") -or (Test-Path -LiteralPath "$stem.pdf") -or (Test-Path -LiteralPath "$stem.emf")){throw 'Choose a fresh output folder'}
$specification=Join-Path $PSScriptRoot 'drawing.json'
& $PythonExecutable -B -X utf8 (Join-Path $PSScriptRoot 'design.py') $work --data $specification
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
function Set-VectorFrame([string]$Path,[double]$Width,[double]$Height) {

    $raw=[IO.File]::ReadAllBytes($Path)
    if([BitConverter]::ToInt32($raw,0) -ne 1 -or [BitConverter]::ToInt32($raw,40) -ne 1179469088 -or [BitConverter]::ToInt32($raw,48) -ne $raw.Length){throw 'The page must be an enhanced metafile'}
    $x=[int][math]::Round(2540*$Width/72)
    $y=[int][math]::Round(2540*$Height/72)
    $rw=[BitConverter]::ToInt32($raw,72)
    $rh=[BitConverter]::ToInt32($raw,76)
    $mw=[BitConverter]::ToInt32($raw,80)
    $mh=[BitConverter]::ToInt32($raw,84)
    if([math]::Abs([BitConverter]::ToInt32($raw,16)*$mw*100/$rw-$x) -gt 25 -or [math]::Abs([BitConverter]::ToInt32($raw,20)*$mh*100/$rh-$y) -gt 25){throw 'Drawing bounds do not match the PowerPoint canvas'}
    $z=[int[]]@(0,0,$x,$y)
    for($i=0;$i -lt 4;$i++){[BitConverter]::GetBytes($z[$i]).CopyTo($raw,24+4*$i)}
    [IO.File]::WriteAllBytes($Path,$raw)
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
    $slide.Name='Paired loads and fixed-point fatigue assessment'
    $slide.FollowMasterBackground=0
    $slide.Background.Fill.Solid()
    $slide.Background.Fill.ForeColor.RGB=16777215
    $arrowMap=@{}
    foreach($n in $layout.arrows){$arrowMap[$n]=$true}
    $count=0
    for($i=1;$i -le $slide.Shapes.Count;$i++){
        $group=$slide.Shapes.Item($i)
        if($group.Type -ne 6){continue}
        for($j=1;$j -le $group.GroupItems.Count;$j++){
            $part=$group.GroupItems.Item($j)
            if($arrowMap.ContainsKey($part.Name)){
                $weight=[int][math]::Round($part.Line.Weight*100)
                Set-FlowArrow $part ($part.Line.BeginArrowheadStyle -eq 2) $weight
                $count++
            }
        }
    }
    if($count -ne $layout.arrows.Count){throw "Only $count arrows identified"}
    $log.arrowsEdited=$count
    foreach($id in @('a','b','c','d','e')){
        $section=$slide.Shapes.Item('Section '+$id)
        $topic=Get-PlatePart $section ('Topic '+$id)
        $topic.TextFrame.TextRange.Font.Name='Times New Roman'
        $topic.TextFrame.TextRange.Font.Bold=-1
        $topic.TextFrame.WordWrap=0
        $section.AlternativeText=$topic.TextFrame.TextRange.Text
    }
    $slide.Shapes.Item('Two recorded stress histories at J14 on M58').AlternativeText='Concurrent dynamic and static stress histories at 12 metres per second for four retained seconds on M58.'
    $slide.Shapes.Item('Necessary and sufficient counts for the continuous target').AlternativeText='Five disjoint regions and a feasible five-point layout give matching bounds at 99.9 percent peak retention.'
    $notes=$slide.NotesPage.Shapes.Placeholders.Item(2)
    if($notes.TextFrame.TextRange.Text -notlike '*Mroczek*'){throw 'Missing source notes'}
    $notes.TextFrame.TextRange.Font.Name='Times New Roman'
    $notes.TextFrame.TextRange.Font.Size=[single]10
    $log.edits=@('Background','Native arrowheads','Panel names','Alt text','Notes')
    $native=Join-Path $work 'native.pptx'
    $src.SaveCopyAs($native,24)
    $log.nativeHash=(Get-FileHash -LiteralPath $native -Algorithm SHA256).Hash
    & $PythonExecutable -B -X utf8 (Join-Path $PSScriptRoot 'finish.py') $native "$stem.pptx"
    if($LASTEXITCODE -ne 0){throw 'Could not finalise the PowerPoint file'}
    $log.finalHash=(Get-FileHash -LiteralPath "$stem.pptx" -Algorithm SHA256).Hash
    $final=$app.Presentations.Open("$stem.pptx",-1,0,0)
    $f=$final.Slides.Item(1)
    $log.canvas=@($final.PageSetup.SlideWidth,$final.PageSetup.SlideHeight)
    $log.topLevel=$f.Shapes.Count
    $log.notes=$f.NotesPage.Shapes.Placeholders.Item(2).TextFrame.TextRange.Text
    if($final.Slides.Count -ne 1 -or $log.notes -notlike '*10.5194/wes-8-807-2023*'){throw 'Reopening test failed'}
    $range=$final.PrintOptions.Ranges.Add(1,1)
    $final.ExportAsFixedFormat("$stem.pdf",2,2,0,1,1,0,$range,4,'',$false,$true,$false,$false,$false)
    $f.Shapes.Range().Export("$stem.emf",5)
    Set-VectorFrame "$stem.emf" $final.PageSetup.SlideWidth $final.PageSetup.SlideHeight
    $log.pdfHash=(Get-FileHash -LiteralPath "$stem.pdf" -Algorithm SHA256).Hash
    $log.emfHash=(Get-FileHash -LiteralPath "$stem.emf" -Algorithm SHA256).Hash
    if($Preview){
        $f.Export((Join-Path $work 'slide.png'),'PNG',2700,2370)
        $f.Export((Join-Path $work 'print.png'),'PNG',1080,948)
    }
    $log.end=[DateTimeOffset]::Now.ToString('o')
    $log|ConvertTo-Json -Depth 8|Set-Content -LiteralPath (Join-Path $work 'PowerPoint.json') -Encoding utf8
    Write-Output ($app.Name+' '+$log.build+' | '+$count+' native arrows')
    Get-Item -LiteralPath "$stem.pptx","$stem.pdf","$stem.emf" | Select-Object Name,Length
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
