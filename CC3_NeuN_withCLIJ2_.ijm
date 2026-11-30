
// Input your directory
Dialog.create("CC3 & NeuN quantification");
Dialog.addDirectory("Input directory", "/Users/lucawolfs/Desktop/N&C/Major_internship_component/viral_induction_CC3_GFP_NeuN_staining/images/");
Dialog.addDirectory("Output directory", "/Users/lucawolfs/2_Output_folder_for_macro/");
Dialog.addString("Name of output file. Must end in .csv", "quantification_NeuN_CC3.csv");
Dialog.addNumber("DAPI channel", 4);
Dialog.addNumber("NeuN channel", 1);
Dialog.addNumber("Cleaved Caspase 3 channel", 2);
Dialog.addNumber("GFP channel", 3);
Dialog.show();

input_Directory = Dialog.getString();
output_Directory = Dialog.getString();
output_file_name = Dialog.getString();
DAPI_channel     = Dialog.getNumber();
NeuN_channel     = Dialog.getNumber();
CC3_channel      = Dialog.getNumber();
GFP_channel      = Dialog.getNumber();

// Check that information is correctly put in.
if (input_Directory == "" || output_Directory == "")
    exit("Input and output directories must be specified.");
if (DAPI_channel < 1)
    exit("DAPI channel must be a positive number.");
if (NeuN_channel == DAPI_channel || CC3_channel == DAPI_channel || GFP_channel == DAPI_channel)
    exit("MAP2, CC3 and GFP channels cannot be same as DAPI.");

file_list = getFileList(input_Directory);
output_File = output_Directory + output_file_name;

// Create header for output file
File.saveString(
    "ImageName,area_dapi,average_GFP_pos_cells_signal,n_CC3_pos_cells,cc3_pos_cells_per_mm2," +
    "gfp_pos_cells_per_mm2,gfp_positive_cells,CC3pos_GFPpos_cells,n_CC3neg_GFPpos_cells," +
    "n_NeuN_pos_cells,NeuNpos_GFPpos_cells,GFP_NeuN_cc3_pos_cells\n",
    output_File);

// Init GPU
run("CLIJ2 Macro Extensions", "cl_device=");

setBatchMode(true);

for (FILE = 0; FILE < file_list.length; FILE++) {

    // --- Housekeeping at the start of every iteration ---
    run("Close All");
    run("Clear Results");
    roiManager("Reset");
    Ext.CLIJ2_clear();   // flush ALL GPU buffers from previous iteration

    name = toLowerCase(file_list[FILE]);
    if (!(endsWith(name, ".tif") || endsWith(name, ".tiff"))) {
        print("Warning! File with name: " + file_list[FILE] + " has been skipped due to unsupported file type.");
        continue;
    }
	
    print("File: " + (FILE + 1) + " out of " + file_list.length + " being processed");
    print("File: " + file_list[FILE]);

    run("Bio-Formats Importer", "open=[" + input_Directory + file_list[FILE] + "] autoscale color_mode=Default view=Hyperstack stack_order=XYCZT");
    
	getDimensions(width, height, channels, slices, frames);
	
    name_input    = file_list[FILE];
    original_name = getTitle();

    run("Duplicate...", "duplicate entire stack");
    dupe_name = getTitle();
    selectWindow(dupe_name);
    close(original_name);

    // =====================================================================
    // DAPI mask → tissue area
    // =====================================================================
    selectWindow(dupe_name);
    Stack.setChannel(DAPI_channel);
    run("Duplicate...", "title=DAPI_mask");
    selectWindow("DAPI_mask");
    setAutoThreshold("Otsu dark");
    run("Convert to Mask");
	run("Dilate");
	run("Dilate");
	run("Dilate");
	run("Dilate");
	run("Dilate");
	run("Dilate");
    run("Create Selection");
    roiManager("add");
    roiManager("Save", output_Directory + "DAPI_roi_temp.roi");
    roiManager("Measure");
    area_dapi = getResult("Area", nResults - 1);
    run("Clear Results");
    roiManager("Reset");
    run("Select None");
    close("DAPI_mask");
    
    print("DAPI ROI created");
    
    // =====================================================================
    // CC3 segmentation via CLIJ2
    // =====================================================================
    selectWindow(dupe_name);
    Stack.setChannel(CC3_channel);
    run("Duplicate...", "title=cc3_input");

    Ext.CLIJ2_pushCurrentZStack("cc3_input");
    close("cc3_input");   // CPU copy no longer needed; data is on GPU

    // Background subtraction (large Gaussian subtract)
    sigma_x = 50.0;
    sigma_y = 50.0;
    Ext.CLIJ2_gaussianBlur2D("cc3_input", cc3_blurred, sigma_x, sigma_y);
    Ext.CLIJ2_subtractImages("cc3_input", cc3_blurred, cc3_bg_subtracted);
    Ext.CLIJ2_release("cc3_input");
    Ext.CLIJ2_release(cc3_blurred);
    

	
    // DoG threshold
    sigma1 = 2;
    sigma2 = 12.0;
    cc3_threshold = 235;
    Ext.CLIJx_thresholdDoG(cc3_bg_subtracted, cc3_thresholded, sigma1, sigma2, cc3_threshold, 1.0);
    Ext.CLIJ2_release(cc3_bg_subtracted);
    
    // Erode
    Ext.CLIJ2_erodeSphere(cc3_thresholded, cc3_thresholded_eroded);
    Ext.CLIJ2_release(cc3_thresholded);

    // Morphological closing
    Ext.CLIJ2_closingBox(cc3_thresholded_eroded, cc3_closed, 1.0);
    Ext.CLIJ2_release(cc3_thresholded_eroded);

    // Connected components
    Ext.CLIJ2_connectedComponentsLabelingBox(cc3_closed, cc3_labeled);
    Ext.CLIJ2_release(cc3_closed);

    // Size filter
    Ext.CLIJ2_excludeLabelsOutsideSizeRange(cc3_labeled, cc3_sized, 100, 10000.0);
    Ext.CLIJ2_release(cc3_labeled);

    Ext.CLIJ2_pull(cc3_sized);
    rename("CC3_seg");
    run("glasbey_on_dark");
    Ext.CLIJ2_release(cc3_sized);

    // Convert label image → binary mask and count particles
    selectWindow("CC3_seg");
    run("8-bit");
    setThreshold(1, 255, "raw");
    run("Convert to Mask");
    run("Analyze Particles...", "size=0-Infinity circularity=0-1 show=Nothing add");
    n_CC3_pos_cells = roiManager("count");
    cc3_pos_cells_per_mm2 = n_CC3_pos_cells / (area_dapi / 1e6);
    run("Clear Results");
    roiManager("Reset");
    run("Select None");
    
    print("CC3+ cells counted");

	// =====================================================================
    // GFP segmentation via CLIJ2
    // =====================================================================
    selectWindow(dupe_name);
    Stack.setChannel(GFP_channel);
    run("Duplicate...", "title=gfp_input");

    Ext.CLIJ2_pushCurrentZStack("gfp_input");
    close("gfp_input");   // CPU copy no longer needed

    // Background subtraction
    sigma_x = 50.0;
    sigma_y = 50.0;
    Ext.CLIJ2_gaussianBlur2D("gfp_input", gfp_blurred, sigma_x, sigma_y);
    Ext.CLIJ2_subtractImages("gfp_input", gfp_blurred, gfp_bg_subtracted);
    Ext.CLIJ2_release("gfp_input");
    Ext.CLIJ2_release(gfp_blurred);
    
    // --- Adaptive threshold for GFP ---
	Ext.CLIJ2_pull(gfp_bg_subtracted);
	rename("gfp_bg_subtract");
	selectWindow("gfp_bg_subtract");
	roiManager("Open", output_Directory + "DAPI_roi_temp.roi");
	roiManager("select", 0);
	getStatistics(area, mean);
	gfp_threshold = minOf(mean * 4.25, 150);
	run("Select None");
	Ext.CLIJ2_pushCurrentZStack("gfp_bg_subtract");
	roiManager("Reset");    
	run("Clear Results");
	  
    // DoG threshold
    sigma1 = 10;
    sigma2 = 25;
    Ext.CLIJx_thresholdDoG("gfp_bg_subtract", gfp_thresholded, sigma1, sigma2, gfp_threshold, 1.0);
    Ext.CLIJ2_release("gfp_bg_subtract");

	// Opening box to remove thin structures
	Ext.CLIJ2_openingBox(gfp_thresholded, gfp_opened, 5.0);
	Ext.CLIJ2_release(gfp_thresholded);
	
	// erode to reduce GFP ROIs after opening box
	Ext.CLIJ2_erodeSphere(gfp_opened, gfp_eroded1);
	Ext.CLIJ2_erodeSphere(gfp_eroded1, gfp_eroded2);
	Ext.CLIJ2_erodeSphere(gfp_eroded2, gfp_eroded3);
	Ext.CLIJ2_erodeSphere(gfp_eroded3, gfp_eroded4);
	Ext.CLIJ2_erodeSphere(gfp_eroded4, gfp_eroded5);
	Ext.CLIJ2_erodeSphere(gfp_eroded5, gfp_eroded6);
	Ext.CLIJ2_erodeSphere(gfp_eroded6, gfp_eroded7);
	Ext.CLIJ2_release(gfp_opened);
	Ext.CLIJ2_release(gfp_eroded1);
	Ext.CLIJ2_release(gfp_eroded2);
	Ext.CLIJ2_release(gfp_eroded3);
	Ext.CLIJ2_release(gfp_eroded4);
	Ext.CLIJ2_release(gfp_eroded5);
	Ext.CLIJ2_release(gfp_eroded6);
	
    // Connected components
    Ext.CLIJ2_connectedComponentsLabelingBox(gfp_eroded7, gfp_labeled);
    Ext.CLIJ2_release(gfp_eroded7);

    // Size filter
    Ext.CLIJ2_excludeLabelsOutsideSizeRange(gfp_labeled, gfp_sized, 80, 10000.0);
    Ext.CLIJ2_release(gfp_labeled);
    
    
    Ext.CLIJ2_pull(gfp_sized);
    rename("GFP_seg");
    run("glasbey_on_dark");
    Ext.CLIJ2_release(gfp_sized);

    // Convert label image → binary mask and count particles
    selectWindow("GFP_seg");
    run("8-bit");
    setThreshold(1, 255, "raw");
    run("Convert to Mask");
    roiManager("Reset");
    run("Analyze Particles...", "size=0-Infinity circularity=0.5-1 show=Nothing add");
    n_GFP_pos_cells = roiManager("count");
     gfp_pos_cells_per_mm2 = n_GFP_pos_cells / (area_dapi / 1e6);
    run("Clear Results");
    
    // Calculate average GFP signal intensity for GFP+ cells
    selectWindow("gfp_bg_subtract");
    roiManager("Deselect");
    roiManager("Measure");
    total_GFP_intensity = 0; 
    
    for (i = 0; i < n_GFP_pos_cells; i++) {
    total_GFP_intensity += getResult("Mean", i);
    }	
    
	average_GFP_pos_cells_signal = total_GFP_intensity / n_GFP_pos_cells;
	run("Clear Results");
	close("gfp_bg_subtract");
    
    print("GFP+ cells measured"); 
  	
    // =====================================================================
    // Co-localisation: count GFP ROIs that overlap CC3 mask
    // =====================================================================
    GFPandCC3_pos_cells = 0;
    
    // Explicitly select CC3_seg so we always measure the right window
    if (!isOpen("CC3_seg")) {
        print("ERROR: CC3_seg window missing for file: " + name_input + " — skipping co-localisation.");
    } else {
        selectWindow("CC3_seg");
        for (i = 0; i < n_GFP_pos_cells; i++) {
            roiManager("select", i);
            getStatistics(area, mean);
            if (mean > 17.5) {
                GFPandCC3_pos_cells++;
            }
        }
    }

    GFPpos_CC3neg_cells = n_GFP_pos_cells - GFPandCC3_pos_cells;
    roiManager("Reset");
    
    print("GFP+ CC3+ cells counted");


	// =====================================================================
  	// NeuN segmentation via CLIJ2
  	// =====================================================================
	selectWindow(dupe_name);
    Stack.setChannel(NeuN_channel);
    run("Duplicate...", "title=NeuN_input");

    Ext.CLIJ2_pushCurrentZStack("NeuN_input");
    close("NeuN_input");   // CPU copy no longer needed; data is on GPU

    // Background subtraction (large Gaussian subtract)
    sigma_x = 50.0;
    sigma_y = 50.0;
    Ext.CLIJ2_gaussianBlur2D("NeuN_input", NeuN_blurred, sigma_x, sigma_y);
    Ext.CLIJ2_subtractImages("NeuN_input", NeuN_blurred, NeuN_bg_subtracted);
    Ext.CLIJ2_release("NeuN_input");
    Ext.CLIJ2_release(NeuN_blurred);
    
   
	    
    // DoG threshold
    sigma1 = 2.0;
    sigma2 = 20.0;
    NeuN_threshold = 215;
    Ext.CLIJx_thresholdDoG(NeuN_bg_subtracted, NeuN_thresholded, sigma1, sigma2, NeuN_threshold, 1.0);
    Ext.CLIJ2_release(NeuN_bg_subtracted);

    // Erode
    Ext.CLIJ2_erodeSphere(NeuN_thresholded, NeuN_thresholded_eroded);
    Ext.CLIJ2_release(NeuN_thresholded);
    
    // Morphological closing
    Ext.CLIJ2_closingBox(NeuN_thresholded_eroded, NeuN_closed, 1.0);
    Ext.CLIJ2_release(NeuN_thresholded_eroded);
    
    // Connected components
    Ext.CLIJ2_connectedComponentsLabelingBox(NeuN_closed, NeuN_labeled);
    Ext.CLIJ2_release(NeuN_closed);

    // Size filter
    Ext.CLIJ2_excludeLabelsOutsideSizeRange(NeuN_labeled, NeuN_sized, 80, 10000.0);
    Ext.CLIJ2_release(NeuN_labeled);

    Ext.CLIJ2_pull(NeuN_sized);
    rename("NeuN_seg");
    run("glasbey_on_dark");
    Ext.CLIJ2_release(NeuN_sized);

    // Convert label image → binary mask → count number of NeuN positive cells 
    selectWindow("NeuN_seg");
    run("8-bit");
    setThreshold(1, 255, "raw");
    run("Convert to Mask");
    run("Analyze Particles...", "size=0-Infinity circularity=0-1 show=Nothing add");
	n_NeuN_pos_cells = roiManager("count");
	roiManager("Reset");
	
	print("NeuN+ cells counted");

	// =====================================================================
    // Co-localisation: count NeuN ROIs that overlap GFP and CC3
    // =====================================================================
	GFPandNeuN_pos_cells = 0;
	GFP_NeuN_cc3_pos_cells =0;
	
	if (!isOpen("NeuN_seg")) {
	    print("ERROR: NeuN_seg window missing for file: " + name_input + " — skipping co-localisation.");
	} else {
	    selectWindow("GFP_seg");
	    run("Analyze Particles...", "size=0-Infinity circularity=0.5-1 show=Nothing add");
	    for (i = 0; i < n_GFP_pos_cells; i++) {

	   		selectWindow("NeuN_seg");
	   		roiManager("select", i);
	        getStatistics(area, NeuN_mean);
	        
	        selectWindow("CC3_seg");
	 		roiManager("select", i);
			getStatistics(area, CC3_mean);
	        if (NeuN_mean > 25) {
	            GFPandNeuN_pos_cells++;
	        		if (CC3_mean > 17.5) 
					GFP_NeuN_cc3_pos_cells++;
			}
	    }
	}
	
	print("GFP+ NeuN+ (CC3+) cells counted");

    // =====================================================================
    // Write result line
    // =====================================================================
    line = name_input + "," + area_dapi + "," + average_GFP_pos_cells_signal + "," + n_CC3_pos_cells +  "," + cc3_pos_cells_per_mm2 + "," + 
		gfp_pos_cells_per_mm2 + "," + n_GFP_pos_cells + "," +
		GFPandCC3_pos_cells + "," + GFPpos_CC3neg_cells + "," + 
		n_NeuN_pos_cells + "," + GFPandNeuN_pos_cells + "," + GFP_NeuN_cc3_pos_cells;
    File.append(line, output_File);
    print(" → CC3+ cells: " + n_CC3_pos_cells + " | GFP+ cells: " + n_GFP_pos_cells + " | average GFP+ cell signal intensity: " + average_GFP_pos_cells_signal+ 
          " | CC3 GFP double-pos: " + GFPandCC3_pos_cells + " | NeuN+ cells: " + n_NeuN_pos_cells + " | NeuN GFP double-pos: " + GFPandNeuN_pos_cells + " | NeuN GFP CC3 triple-pos:"+GFP_NeuN_cc3_pos_cells);

    // --- Clean up everything before next iteration ---
    run("Clear Results");
    roiManager("Reset");
    run("Select None");
    run("Close All");
    Ext.CLIJ2_clear();

}

setBatchMode(false);

showMessage("All images processed. Results saved to:\n" + output_Directory + output_file_name);
