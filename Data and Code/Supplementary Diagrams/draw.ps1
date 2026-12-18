param([string]$OutputDirectory='',[ValidateSet('All','S1','S20','S30')][string]$Figure='All')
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

$ErrorActionPreference='Stop'
Set-StrictMode -Version Latest
if($PSVersionTable.PSVersion.Major -lt 7){throw 'PowerShell 7 or newer is required'}
if([string]::IsNullOrWhiteSpace($OutputDirectory)){$OutputDirectory=Join-Path $PSScriptRoot 'reconstructed'}
$outDir=[System.IO.Path]::GetFullPath($OutputDirectory)
if($Figure -eq 'All'){
    $psExe=(Get-Process -Id $PID).Path
    foreach($id0 in @('S1','S20','S30')){
        & $psExe -NonInteractive -NoProfile -File $PSCommandPath -OutputDirectory $outDir -Figure $id0
        if($LASTEXITCODE -ne 0){throw ('PowerPoint did not complete '+$id0)}
    }
    return
}
foreach($tag in @($Figure)){foreach($ext in @('pdf','pptx','emf')){if(Test-Path -LiteralPath (Join-Path $outDir ('Figure_'+$tag+'.'+$ext))){throw 'Use an empty output directory'}}}
function Set-JournalTextFallback ([string]$File) {
    $archive=[System.IO.Compression.ZipFile]::Open($File,[System.IO.Compression.ZipArchiveMode]::Update)
    try{
        $entry=$archive.GetEntry('ppt/slides/slide1.xml')
        $stream=$entry.Open()
        try{
            $reader=[System.IO.StreamReader]::new($stream,[System.Text.Encoding]::UTF8,$true,4096,$true)
            $xml=$reader.ReadToEnd();$reader.Dispose()
            $xml=$xml -replace '(<a:latin typeface="Times New Roman"[^>]*/>)(?!<a:ea)', '$1<a:ea typeface="Times New Roman"/><a:cs typeface="Times New Roman"/>'
            $xml=$xml.Replace('altLang="zh-CN"','altLang="en-US"')
            $trial=[xml]$xml
            $bytes=[System.Text.UTF8Encoding]::new($false).GetBytes($xml)
            $stream.Position=0;$stream.SetLength(0);$stream.Write($bytes,0,$bytes.Length)
        }finally{$stream.Dispose()}
    }finally{$archive.Dispose()}
}
function Convert-PlateColor ([string]$Hex) {
    $raw=[Convert]::ToInt32($Hex,16)
    return (($raw -band 0xff) -shl 16) + ($raw -band 0xff00) + ($raw -shr 16)
}
function Set-PlateStroke ($Shape,$Item) {
    if($Item.color -eq ''){$Shape.Line.Visible=0;return}
    $pen=$Shape.Line
    $pen.Visible=-1
    $pen.ForeColor.RGB=[int](Convert-PlateColor $Item.color)
    $pen.Weight=[single]$Item.lw
    if([int]$Item.dash -gt 1){$pen.DashStyle=[int]$Item.dash}
    if($Item.arr -gt 0){
        $pen.EndArrowheadStyle=2
        $pen.EndArrowheadLength=[int]$Item.arr
        $pen.EndArrowheadWidth=2
    }
    if($Item.arr -lt 0){
        $pen.BeginArrowheadStyle=2;$pen.EndArrowheadStyle=2
        $pen.BeginArrowheadLength=2;$pen.EndArrowheadLength=2
        $pen.BeginArrowheadWidth=2;$pen.EndArrowheadWidth=2
    }
}
function Set-PlateFill ($Shape,$Item) {
    if($Item.fill -eq ''){$Shape.Fill.Visible=0}
    else{$Shape.Fill.Visible=-1;$Shape.Fill.Solid();$Shape.Fill.ForeColor.RGB=[int](Convert-PlateColor $Item.fill)}
}
function New-JournalPrimitive ($Slide,$Item,$Events,$GroupName) {
    $types=$Slide.Shapes
    $p=$Item.box;$kind=$Item.kind
    if($kind -eq 'text'){
        $obj=$types.AddTextbox(1,[single]$p[0],[single]$p[1],[single]$p[2],[single]$p[3])
        $obj.Line.Visible=0;$obj.Fill.Visible=0
        $frame=$obj.TextFrame
        $frame.AutoSize=0;$frame.WordWrap=0
        $frame.MarginLeft=0;$frame.MarginTop=0;$frame.MarginRight=0;$frame.MarginBottom=0
        $frame.VerticalAnchor=3
        $range=$frame.TextRange
        $range.Text=[string]$Item.label
        $font=$range.Font
        $range.LanguageID=1033
        $font.Name='Times New Roman';$font.NameFarEast='Times New Roman';$font.NameAscii='Times New Roman'
        $obj.TextFrame2.TextRange.Font.NameFarEast='Times New Roman'
        $font.Size=[single]$Item.size
        $font.Color.RGB=[int](Convert-PlateColor $Item.color)
        $font.Bold=if([bool]$Item.bold){-1}else{0}
        $font.Italic=0
        $fmt=$range.ParagraphFormat
        $fmt.Bullet.Visible=0
        $fmt.SpaceBefore=0;$fmt.SpaceAfter=0;$fmt.Alignment=[int]$Item.align
        $box=$obj.TextFrame2.TextRange
        [void]$Events.Add(@{group=$GroupName;text=$Item.label;box=$p;ink=@([double]$box.BoundLeft,[double]$box.BoundTop,[double]$box.BoundWidth,[double]$box.BoundHeight);size=$Item.size})
    }elseif($kind -in @('line','flow')){
        if($kind -eq 'flow'){$obj=$types.AddConnector(1,[single]$p[0],[single]$p[1],[single]$p[2],[single]$p[3])}
        else{$obj=$types.AddLine([single]$p[0],[single]$p[1],[single]$p[2],[single]$p[3])}
        Set-PlateStroke $obj $Item
    }elseif($kind -in @('oval','rect')){
        $shapeId=if($kind -eq 'oval'){9}else{1}
        $obj=$types.AddShape($shapeId,[single]$p[0],[single]$p[1],[single]$p[2],[single]$p[3])
        Set-PlateStroke $obj $Item
        Set-PlateFill $obj $Item
    }elseif($kind -eq 'path'){
        $b=$types.BuildFreeform(0,[single]$p[0][0],[single]$p[0][1])
        for($k=1;$k -lt $p.Count;$k++){
            $b.AddNodes(0,0,[single]$p[$k][0],[single]$p[$k][1])
        }
        $obj=$b.ConvertToShape()
        Set-PlateStroke $obj $Item
        Set-PlateFill $obj $Item
    }else{throw "Unrecognized type $kind"}
    $obj.Shadow.Visible=0
    $obj.Name=[string]$Item.name
    return $obj.Id
}
function Get-PlateStats ($Shapes) {
    $st=[ordered]@{objects=0;text=0;connectors=0;arrows=0;groups=0;pictures=0;paths=0}
    for($k=1;$k -le $Shapes.Count;$k++){
        $s=$Shapes.Item($k)
        if($s.Type -eq 6){
            $st.groups++
            $child=Get-PlateStats $s.GroupItems
            foreach($key in $child.Keys){$st[$key]+=$child[$key]}
        }else{
            $st.objects++
            if($s.Type -eq 17){$st.text++}
            if($s.Type -in @(11,13)){$st.pictures++}
            if($s.Type -eq 5){$st.paths++}
            if($s.Connector -eq -1){$st.connectors++}
            if($s.Line.EndArrowheadStyle -gt 1){$st.arrows++}
        }
    }
    return $st
}
$specDir=Join-Path $PSScriptRoot 'geometry'
$fileList=@(foreach($tag in @($Figure)){Get-Item -LiteralPath (Join-Path $specDir ('Figure_'+$tag+'.json'))})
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
for($k=0;$k -lt 30;$k++){
    try{$app=[JournalPptActive]::Get();if($app -and $app.Name -like '*Microsoft PowerPoint*'){break}}catch{}
    Start-Sleep -Milliseconds 400
}
if(!$app -and (Get-Process -Name POWERPNT -ErrorAction SilentlyContinue)){
    $app=New-Object -ComObject PowerPoint.Application.16
}
if(!$app -or $app.Name -notlike '*Microsoft PowerPoint*'){throw 'No Microsoft PowerPoint session'}
"Using $($app.Name) $($app.Version) from $($app.Path)"
try{
    $blank=$app.Presentations.Add(0)
    foreach($src in $fileList){
        $spec=Get-Content -Raw -LiteralPath $src.FullName -Encoding UTF8 | ConvertFrom-Json -Depth 35
        $id=$src.BaseName
        [void][System.IO.Directory]::CreateDirectory($outDir)
        $base=Join-Path $outDir $id
        $events=[System.Collections.Generic.List[object]]::new()
        $doc=$app.Presentations.Add(0)
        try{
            $doc.PageSetup.SlideWidth=[single]$spec.width
            $doc.PageSetup.SlideHeight=[single]$spec.height
            $slide=$doc.Slides.Add(1,12)
            $slide.FollowMasterBackground=0
            $slide.Background.Fill.Solid()
            $slide.Background.Fill.ForeColor.RGB=16777215
            $expected=0
            foreach($itemSet in $spec.groups){
                $indices=[System.Collections.Generic.List[object]]::new()
                foreach($item in $itemSet.items){
                    try{$oid=New-JournalPrimitive $slide $item $events $itemSet.name}
                    catch{throw "At $id $($itemSet.name) $($item.name) $($_.Exception.Message) $($_.ScriptStackTrace)"}
                    [void]$indices.Add([int]$slide.Shapes.Count)
                    $expected++
                }
                if($indices.Count -gt 1){
                    $grp=$slide.Shapes.Range([object[]]$indices.ToArray()).Group()
                    $grp.Name=$itemSet.name
                }
            }
            if($spec.sources.Count -gt 0){
                $body=$slide.NotesPage.Shapes.Placeholders.Item(2).TextFrame.TextRange
                $body.Text=('Sources' + [char]13 + ($spec.sources -join [char]13))
                $body.Font.Name='Times New Roman';$body.Font.Size=11
                $body.Paragraphs(1,1).ParagraphFormat.Bullet.Visible=0
                $body.Paragraphs(1,1).Font.Bold=-1
                $body.Paragraphs(2,$spec.sources.Count).Font.Bold=0
                $body.Paragraphs(2,$spec.sources.Count).ParagraphFormat.Bullet.Visible=-1
            }
            $doc.SaveCopyAs("$base.pptx",24)
            Set-JournalTextFallback "$base.pptx"
            $doc.Saved=-1
        }catch{$doc.Saved=-1;$doc.Close();$doc=$null;throw}
        $file=(Get-Item -LiteralPath "$base.pptx").FullName
        $chk=$null
        for($idx=1;$idx -le 4;$idx++){
            try{
                Start-Sleep -Milliseconds (350*$idx)
                if($idx -le 2){$chk=$app.Presentations.Open($file,-1,0,0)}
                else{$chk=$app.Presentations.Open2007($file,-1,-1,0,0)}
                if($chk){break}
            }catch{Write-Output "Read pass $idx $($_.Exception.Message)"}
        }
        if(!$chk){throw "Could not reopen $file"}
        try{
            $s=$chk.Slides.Item(1);$stat=Get-PlateStats $s.Shapes
            $chk.SaveCopyAs("$base.pdf",32)
            $s.Shapes.Range().Export("$base.emf",5)
            Set-VectorFrame "$base.emf" $chk.PageSetup.SlideWidth $chk.PageSetup.SlideHeight
            $note=$s.NotesPage.Shapes.Placeholders.Item(2).TextFrame.TextRange.Text
            foreach($ref in $spec.sources){if(!$note.Contains($ref)){throw "Missing source $ref"}}
            if($stat.pictures -gt 0 -or $stat.objects -ne $expected -or $stat.text -ne $events.Count){throw 'Native object count mismatch'}
            "$($app.Name) $($app.Version) $id $($stat.objects) objects including $($stat.text) editable labels and $($stat.connectors) connectors"
        }finally{
            try{$chk.Close()}catch{Write-Verbose 'Read-back presentation released'}
            try{$doc.Saved=-1;$doc.Close()}catch{Write-Verbose 'PowerPoint already released the drawing presentation'}
            $doc=$null
        }
    }
}finally{
    try{if($doc){$doc.Saved=-1;$doc.Close()}}catch{}
    try{$blank.Saved=-1;$blank.Close();if(!$wasOpen -and $app.Presentations.Count -eq 0){$app.Quit()}}catch{Write-Verbose "PowerPoint closed the private automation instance"}
    [void][Runtime.InteropServices.Marshal]::ReleaseComObject($app)
    if(!$wasOpen){[void]$launch.WaitForExit(8000)}
}
