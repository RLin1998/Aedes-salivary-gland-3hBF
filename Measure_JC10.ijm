// Run from ImageJ, or in batch with "path/to/Mitochondria|path/to/Figure_3_source_data".
// Images remain on their original 16-bit scale. The PNGs are for display only.
args=getArgument();
if (args=="") {
    input=getDirectory("Select the Mitochondria folder");
    root=getDirectory("Select Figure_3_source_data containing ROI_vertices.csv");
} else {
    parts=split(args,"|");
    input=parts[0]+"/"; root=parts[1]+"/";
}
data=root; roi=root+"ROI/"; display=root+"Display/";
File.makeDirectory(roi); File.makeDirectory(display);
rows=split(File.openAsString(data+"ROI_vertices.csv"),"\n");
ids=newArray("NBF1","NBF2","NBF3","BF1","BF2","BF3");
if (roiManager("count")>0) exit("Save and close existing ROI Manager selections before running this macro.");
setBatchMode(true);
csvPath=data+"ImageJ_measurements.csv";
File.saveString("sample,file,roi,pixels,mean_raw,sd_raw,min_raw,max_raw,at_65535,at_or_above_65000\n",csvPath);
for (i=0; i<ids.length; i++) {
    id=ids[i];
    fname="";
    for (r=1;r<rows.length;r++){
        a=split(rows[r],",");
        if(a[0]==id) fname=a[2];
    }
    if (fname=="") exit("No filename for "+id);
    open(input+fname);
    if (bitDepth!=16 || getWidth()!=2304 || getHeight()!=2304 || nSlices!=1) exit("Check TIFF: "+fname);
    run("Set Scale...", "distance=0 known=0 unit=pixel");
    names=newArray("T1","T2","B1","B2","B3");
    recordValues(csvPath,id,fname,"field");
    for(j=0;j<names.length;j++) {
        key=names[j];
        xx=newArray(0); yy=newArray(0);
        for(r=1;r<rows.length;r++){
            a=split(rows[r],",");
            if(a[0]==id && a[4]==key){
                xx=Array.concat(xx,parseInt(a[6]));
                yy=Array.concat(yy,parseInt(a[7]));
            }
        }
        if(j<2) makeSelection("polygon",xx,yy);
        else makeRectangle(xx[0],yy[0],160,160);
        roiManager("Add");
        roiManager("Select",j);
        roiManager("Rename",key);
        recordValues(csvPath,id,fname,key);
        if (j<2) {
            run("Enlarge...", "enlarge=-8 pixel");
            recordValues(csvPath,id,fname,key+"_inner8");
        }
        run("Select None");
    }
    roiManager("Deselect");
    roiManager("Save",roi+id+".zip");
    roiManager("Reset");
    // Same linear mapping for all fields, identical sampling.
    run("Scale...", "x=0.25 y=0.25 width=576 height=576 interpolation=Bilinear average create title=field");
    setMinAndMax(0,65535);
    run("8-bit");
    saveAs("PNG",display+id+".png");
    close();close();
    print("Finished "+id+" ("+fname+")");
}
function recordValues(destination,id,fname,key) {
    getRawStatistics(n,mean,min,max,sd,h);
    clipped=0; near=0;
    if(h.length==65536) clipped=h[65535];
    for(b=65000;b<h.length;b++) near+=h[b];
    row=id+","+fname+","+key+","+n+","+d2s(mean,8)+","+d2s(sd,8)+","+min+","+max+","+clipped+","+near;
    File.append(row,destination);
}
