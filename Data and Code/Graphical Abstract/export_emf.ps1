param([Parameter(Mandatory)][string]$PresentationPath,[Parameter(Mandatory)][string]$EmfPath,[string]$ProofDirectory='')
$ErrorActionPreference='Stop'
Set-StrictMode -Version Latest
$path=(Resolve-Path -LiteralPath $PresentationPath).ProviderPath
$dest=[IO.Path]::GetFullPath($EmfPath)
if((Test-Path -LiteralPath $dest) -or [IO.Path]::GetExtension($dest) -ne '.emf'){throw 'Provide an unused EMF path'}
$hash=(Get-FileHash -LiteralPath $path -Algorithm SHA256).Hash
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
try{
    $src=$app.Presentations.Open($path,-1,0,0)
    if($src.Slides.Count -ne 1){throw 'One slide is required'}
    $slide=$src.Slides.Item(1)
    $w=$src.PageSetup.SlideWidth
    $h=$src.PageSetup.SlideHeight
    $log=[ordered]@{time=[DateTimeOffset]::Now.ToString('o');application=$app.Name;build=(Get-Item -LiteralPath $msExe).VersionInfo.ProductVersion;size=@($w,$h);nativeHash=$hash;items=$slide.Shapes.Count}
    $board=$slide.Shapes.AddShape(1,0,0,$w,$h)
    $board.Fill.Solid()
    $board.Fill.ForeColor.RGB=16777215
    $board.Line.Visible=0
    $board.Shadow.Visible=0
    $board.ZOrder(1)
    $slide.Shapes.Range().Export($dest,5)
    Set-VectorFrame $dest $w $h
    $log.emfHash=(Get-FileHash -LiteralPath $dest -Algorithm SHA256).Hash
    if($ProofDirectory){
        $base=[System.IO.Directory]::CreateDirectory($ProofDirectory).FullName
        $slide.Export((Join-Path $base 'native.png'),'PNG',2700,[int](2700*$h/$w))
        $log|ConvertTo-Json -Depth 8|Set-Content -LiteralPath (Join-Path $base 'Export.json') -Encoding utf8
    }
    Write-Output ($app.Name+' '+$log.build+' | '+$log.items+' native top-level objects')
    Get-Item -LiteralPath $dest| Select-Object Name,Length
}finally{
    foreach($doc in @($src)){
        if($null -ne $doc){
            try{$doc.Saved=-1;$doc.Close()}catch{Write-Verbose 'PowerPoint has released its document'}
        }
    }
    if(!$wasOpen){
        try{if($app.Presentations.Count -eq 0){$app.Quit()}}catch{Write-Verbose 'No session left to close'}
    }
    try{[void][Runtime.InteropServices.Marshal]::ReleaseComObject($app)}catch{Write-Verbose 'Application released'}
}

if($hash -ne (Get-FileHash -LiteralPath $path -Algorithm SHA256).Hash){throw 'Underlying presentation has changed'}
