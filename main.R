#designed in Jun 2025
#author: Emanuele Spirito (spirito.e@irea.cnr.it)
#site: CNR-IREA-MI

#citations: 

#Emanuele Spirito @ CNR-IREA (first author)

#Lorenzo Parigi @ CNR-IREA (second author) for writing the smoothing procedure, helping with three dockers composition, maintenance and docker networks, finding the ISOFIT integration best practice

#Federico Filipponi @ CNR-IGAG for his coregistration procedure made with Arosics and GDAL, for the maintenance of the first version of the Docker Container and any hardware-related solution

#Giandomenico De Luca @ CNR-IBE for advice on versions of GDAL and Arosics and for injection of L0 products

#Riccardo Canazza @ CNR-IREA for advice in regrid procedure

#Gabriele Candiani @ CNR-IREA for advisory in naming convention, metadata quality and visual check of results

#Rodolfo Ceriani @ UNIMI-DISAA for user-advisory

#Mirco Boschetti @ CNR-IREA for accelerating the path

#Monica Pepe @ CNR-IREA for guiding the whole procedure, scientific knowledge and coordination

#_____________________________________________________________________
#User inputs ----
#_____________________________________________________________________
pristar_config <- tidytable::fread("/config_folder/pristar_config.csv")
full_230_bands <- pristar_config$INTERPOLATE_BAD_BANDS
bands_for_coreg <- pristar_config$BAND_FOR_COREGISTRATION
prisma_res <- pristar_config$RESOLUTION
save_steps <- pristar_config$SAVE_STEPS
save_side <- pristar_config$SAVE_SIDE
shift_x <- pristar_config$SHIFT_X
shift_y <- pristar_config$SHIFT_Y
n_threads <- as.integer(Sys.getenv("N_CPUS"))
aod_fixed <- pristar_config$AOD_FIXED
pristar_version <- as.numeric(Sys.getenv("PRISTAR_VERSION_NUMBER"))
procedure_order <- strsplit(pristar_config$PROCESSING_LINE, split = ",")[[1]]
target_epsg <- paste0("epsg:",pristar_config$TARGET_EPSG)

INPUTFOLDER = "/space"
OUTPUTFOLDER = "/config_folder/output"
dir.create(OUTPUTFOLDER)

#_____________________________________________________________________
# Main -----
#_____________________________________________________________________
source("/config_folder/functions.R")
#input files identification and output folder structure creation
folder_structure_creation(INPUTFOLDER = INPUTFOLDER,
                          OUTPUTFOLDER = OUTPUTFOLDER,
                          wopt = wopt)

dtm_path = paste0(OUTPUTFOLDER,"/DTM.tif")
aoi_path = paste0(OUTPUTFOLDER,"/AOI.gpkg")

#coregistration band identification
coreg_band_db <- data.frame(user_band_name = c("N","R","G","B"),
           s2_band = c("B08_10m","B04_10m","B03_10m","B02_10m"),
           prs_band = c(52,31,20,10)) |>
  tidytable::as_tidytable() |>
  tidytable::filter(user_band_name == bands_for_coreg)

#define writing options for raster images
wopt <- base::list(filetype="GTiff", progress=FALSE, memfrac=0, gdal=c("COMPRESS=DEFLATE", "PREDICTOR=2", "ZLEVEL=6", "INTERLEAVE=PIXEL", "BIGTIFF=YES", "TILED=YES", "BLOCKXSIZE=128", "BLOCKYSIZE=128", "COPY_SRC_OVERVIEWS=NO", "NUM_THREADS=ALL_CPUS"),
                   #FF
                   # evaluate the need to introducing already a scale factor and offset for the bands (just uncomment the following). 
                   # NB: può essere necessario suppressWarnings() per le funzioni che scrivono i file, per evitare warnings legati al range di valori che va al difuori del datatype (outliers)
                   # datatype="INT2S", offset=0, scale=0.0001, NAflag=-32768,
                   overwrite = TRUE)

#output folder identification
root_folders <- list.dirs(path = OUTPUTFOLDER,
                          recursive = F)

PRISTAR_processing <- function(root_folder,
                               #global options
                               procedure_order,
                               n_threads,
                               pristar_version,
                               save_steps,
                               #coregistration options
                               shift_y,
                               shift_x,
                               prisma_res,
                               target_epsg,
                               coreg_band_db,
                               #isofit options
                               aod_fixed,
                               #coregistration and isofit options
                               dtm_path,
                               #smoothing options
                               full_230_bands,
                               #cropping options
                               aoi_path,
                               #writing options
                               wopt){
  out_folder <-  paste(root_folder, "PRISTAR_processing", sep = "/")
  dir.create(out_folder,
             recursive = F,
             showWarnings = T)
  
  #1.1 identify file paths ----
  he5_path <- base::list.files(path = root_folder, pattern = "^PRS.*\\.he5$", ignore.case = T, full.names = T)
  s2_path <- base::list.files(path = root_folder, pattern = paste0(coreg_band_db$s2_band,".jp2"), recursive = T, full.names = T)
  
  #1.2 identify product_type ----
  product_type <- identify_product_type(he5_path)
  
  #_____________________________________________________________________
  #1.3 create workflow ======
  #_____________________________________________________________________
  
  ##1.3.0 check consistency of chain ----
  if(!check_consistency(procedure_order)){
    stop("Not correct sequence in the procedure_order parameters.")
  }
  
  ##1.3.1 execute unchained operations ----
  select_unchained_operations <- procedure_order[procedure_order %in% c("read","cloud","atcor")]
  select_chained_operations <- procedure_order[!(procedure_order %in% c("read","cloud","atcor"))]
  cloud_present_in_stack <- F
  
  number_of_unchained_operations <- length(select_unchained_operations)
  if(number_of_unchained_operations > 0){
    unchained_out_folder <- paste(out_folder, "0_read", sep = "/")
    dir.create(unchained_out_folder, showWarnings = F, recursive = F)
  }
  for(index_of_unchained_operations in 1:number_of_unchained_operations){
    current_operation <- select_unchained_operations[index_of_unchained_operations]
    
    ##1.3.1.2 "read" operation ----
    if(current_operation == "read"){
      print("READ")
      if(identical(he5_path,character(0))){
        stop(paste0("No he5 file found in ", root_folder))
      }else{
        prismaread_function(product_type = product_type, 
                            he5_path = he5_path, 
                            unchained_out_folder = unchained_out_folder, 
                            root_folder = root_folder,
                            wopt = wopt)
      }
    }
    
    ##1.3.1.3 "cloud" operation ----
    if(current_operation == "cloud"){
      print("CLOUD")
      
      if(product_type == "L0"){
        stop("Generation of cloud mask not relative to the L0 product but to the originary L1 product")
      }
      
      if(product_type == "L2"){
        stop("No generation of cloud mask for L2 product")
      }
      
      cloud_path <- base::list.files(path = unchained_out_folder, pattern = "\\_HCO_CLD.tif$", full.names = T, recursive = F)
      full_path <- base::list.files(path = unchained_out_folder, pattern = "\\_HCO_FULL.tif$", full.names = T, recursive = F)
      if(identical(cloud_path,character(0)) | identical(full_path,character(0))){
        stop(paste0("Lacking either _FULL.tif or _CLD.tif in the folder ",unchained_out_folder))
      }else{
        cloud_mask(cloud_path = cloud_path, 
                   full_path = full_path,
                   wopt = wopt)
      }
      
      cloud_present_in_stack <- T
    }
    
  }
  
  ##1.3.2 execute chained operations ----
  PRISMA_wvl_info <- tidytable::fread(list.files(path = unchained_out_folder,
                                                 pattern = "*.wvl$",
                                                 full.names = T))
  
  PRISMA_angle_info <- tidytable::fread(list.files(path = paste0(unchained_out_folder,"/ATCOR/"),
                                                   pattern = "all_angles_file.csv",
                                                   full.names = T))
  
  PRISMA_config <- tidytable::fread(base::paste0("/config_folder/PRISMA_spectral_configuration.csv")) |>
    tidytable::mutate(band_row = tidytable::row_number()) 
  
  number_of_chained_operations <- length(select_chained_operations)
  name_of_current_output_folder <- ""
  
  print(paste0("Working on ",root_folder))
  
  if(number_of_chained_operations > 0){
    for(index_of_chained_operations in 1:number_of_chained_operations){
      current_operation <- select_chained_operations[index_of_chained_operations]
      
      ###1.3.2.0 check vector chain ----
      name_of_current_output_folder <- check_folder_chain(name_of_current_output_folder = name_of_current_output_folder, 
                                                          out_folder = out_folder, 
                                                          current_operation = current_operation)
      if(index_of_chained_operations == 1){
        input_file_path <- get_starting_prisma_image(unchained_out_folder = unchained_out_folder)
        
        create_thumbnail(input_file_path = input_file_path,
                         out_folder = out_folder)
      }else{
        input_file_path <- output_file_path
      }
      
      output_file_path <- naming_convention(out_folder = out_folder,
                                            input_file_path = input_file_path, 
                                            name_of_current_output_folder = name_of_current_output_folder, 
                                            current_operation = current_operation, 
                                            index_of_chained_operations = index_of_chained_operations,
                                            PRISMA_angle_info = PRISMA_angle_info, 
                                            product_type = product_type)
      
      input_cloud_path <- get_input_cloud_path(cloud_present_in_stack = cloud_present_in_stack,
                                               input_file_path = input_file_path)
      
      output_cloud_path <- get_output_cloud_path(cloud_present_in_stack = cloud_present_in_stack,
                                                 output_file_path = output_file_path)
      
      ##1.3.2.1 "coreg" operation ----
      if(current_operation == "coreg" || current_operation == "ortho"){
        #define extent
        extent_MGRS <- get_extent_MGRS(input_file_path = input_file_path,
                                       target_epsg = target_epsg,
                                       buffer_size = 1000)
        target_ext <- paste(as.double(extent_MGRS[1]), as.double(extent_MGRS[3]), as.double(extent_MGRS[2]), as.double(extent_MGRS[4]), sep=" ")
        
        if(!is.null(input_cloud_path) & !is.null(output_cloud_path)){
          #procedure with cloud in stack
          
          #create stack
          cloud_layer <- terra::rast(input_cloud_path)
          full_layer <- terra::rast(input_file_path)
          input_stack_path <- gsub("*.tif$","_stack.tif",input_file_path)
          output_stack_path <- gsub("*.tif$","_stack.tif",output_file_path)
          terra::writeRaster(x = c(full_layer,cloud_layer),
                             filename = input_stack_path,
                             overwrite = T)
          
          #apply coregistration to the stack
          if(current_operation == "ortho"){
            print("ORTHOCORRECTION")
            #orthoprojection procedure
            coregistration_to_s2(s2_path = s2_path,
                                 input_file_path = input_stack_path,
                                 output_file_path = output_stack_path,
                                 target_epsg = target_epsg, 
                                 target_ext = target_ext, 
                                 PRS_band_for_coreg = coreg_band_db$prs_band,
                                 prisma_res = prisma_res,
                                 shift_x = shift_x, 
                                 shift_y = shift_y,
                                 dtm_path = dtm_path)
          }else{
            print("COREGISTRATION")
            #coregistration procedure
            coregistration_to_s2(s2_path = s2_path,
                                 input_file_path = input_stack_path,
                                 output_file_path = output_stack_path,
                                 target_epsg = target_epsg, 
                                 target_ext = target_ext, 
                                 PRS_band_for_coreg = coreg_band_db$prs_band,
                                 prisma_res = prisma_res,
                                 shift_x = shift_x, 
                                 shift_y = shift_y)
          }
          
          #split reflectance and cloud mask
          read_full_plus_cloud <- terra::rast(output_stack_path)
          cloud_layer <- terra::subset(x = read_full_plus_cloud, subset = c(terra::nlyr(read_full_plus_cloud)))
          full_layer <- terra::subset(x = read_full_plus_cloud, subset = c(1:(terra::nlyr(read_full_plus_cloud)-1)))
          terra::writeRaster(x = full_layer,
                             filename = output_file_path,
                             wopt = wopt,
                             overwrite = T)
          terra::writeRaster(x = cloud_layer,
                             filename = output_cloud_path,
                             wopt = wopt,
                             overwrite = T)
          file.remove(input_stack_path)
          file.remove(output_stack_path)
        }else{
          #procedure without cloud in stack
          
          #apply coregistration to the reflectance image
          if(current_operation == "ortho"){
            print("ORTHOCORRECTION")
            #orthoprojection procedure
            coregistration_to_s2(s2_path = s2_path,
                                 input_file_path = input_file_path,
                                 output_file_path = output_file_path,
                                 target_epsg = target_epsg, 
                                 target_ext = target_ext, 
                                 PRS_band_for_coreg = coreg_band_db$prs_band,
                                 prisma_res = prisma_res,
                                 shift_x = shift_x, 
                                 shift_y = shift_y,
                                 dtm_path = dtm_path)
          }else{
            print("COREGISTRATION")
            #coregistration procedure
            coregistration_to_s2(s2_path = s2_path,
                                 input_file_path = input_file_path,
                                 output_file_path = output_file_path,
                                 target_epsg = target_epsg, 
                                 target_ext = target_ext, 
                                 PRS_band_for_coreg = coreg_band_db$prs_band,
                                 prisma_res = prisma_res,
                                 shift_x = shift_x, 
                                 shift_y = shift_y)
          }
        }
        
        #remove temp files
        suppressWarnings(rm(list=c("cloud_layer","full_layer","read_full_plus_cloud")))
        invisible(gc())
        tryCatch(terra::tmpFiles(current = FALSE, orphan = TRUE, remove = TRUE), error = function(e){return(NULL)})
        
        file.remove(list.files(path = dirname(output_file_path),
                               pattern = "*.xml$",
                               full.names = T))
        
      }
      
      ##1.3.2.2 "crop" operation ----
      if(current_operation == "crop"){
        print("CROP")
        
        if(!is.null(input_cloud_path) & !is.null(output_cloud_path)){
          crop_function(aoi_path = aoi_path,
                        input_file_path = input_cloud_path, 
                        output_file_path = output_cloud_path)
        }
        
        crop_function(aoi_path = aoi_path,
                      input_file_path = input_file_path, 
                      output_file_path = output_file_path)
      }
      
      ##1.3.2.3 "smooth" operation ----
      if(current_operation == "smooth"){
        print("SMOOTH")

        if(!is.null(input_cloud_path) & !is.null(output_cloud_path)){
          file.copy(from = input_cloud_path,
                    to = output_cloud_path,
                    copy.mode = F)
        }
        
        smooth_spectra(input_file_path = input_file_path,
                       PRISMA_config = PRISMA_config,
                       PRISMA_wvl_info = PRISMA_wvl_info,
                       full_230_bands = full_230_bands,
                       n_threads = n_threads,
                       output_file_path = output_file_path)
      }
      
      ##1.3.2.4 "isofit" operation ----
      if(current_operation == "isofit"){
        print("ISOFIT ATMOSPHERIC CORRECTION")
        
        if(product_type == "L0"){
          stop("Generation of geometry angles not of the L0 product but to the originary L1 product")
        }
        
        if(product_type == "L2"){
          stop("The L2 product is already in reflectance, so do not need any atcor.")
        }
        
        if(!is.null(input_cloud_path) & !is.null(output_cloud_path)){
          file.copy(from = input_cloud_path,
                    to = output_cloud_path,
                    copy.mode = F)
        }
        
        isofit_atcor(output_file_path = output_file_path,
               input_file_path = input_file_path,
               PRISMA_wvl_info = PRISMA_wvl_info, 
               root_folder = root_folder,
               PRISMA_angle_info = PRISMA_angle_info,
               n_threads = n_threads,
               aod_fixed = aod_fixed,
               pristar_version = pristar_version,
               dtm_path = dtm_path,
               save_steps = save_steps)
        
      }
      
      ##1.3.2.5 adding metadata to the result  ----
      print("ADD PRISMA METADATA")
        add_PRISMA_metadata(output_file_path = output_file_path,
                            PRISMA_wvl_info = PRISMA_wvl_info,
                            PRISMA_angle_info = PRISMA_angle_info,
                            PRISMA_config = PRISMA_config,
                            full_230_bands = full_230_bands,
                            pristar_version = pristar_version,
                            wopt = wopt,
                            save_steps = save_steps)
      
        
      #we remove intermediate steps if the "save_side" parameter is disabled
        clean_output_folder(save_side = save_side,
                            output_file_path = output_file_path)
    }
    invisible(gc())
  }
  
  #if user asked not to save intermediate steps
  clean_inter_steps(save_steps = save_steps,
                    out_folder = out_folder,
                    current_operation = current_operation)
  
  #if user asked not to save side files for the reading folder we can now, after all steps,
  #to clean that folder
  clean_output_folder(save_side = save_side,
                      output_file_path = get_starting_prisma_image(unchained_out_folder = unchained_out_folder),
                      read_folder = T)
  
  invisible(gc())
  
}

lapply(root_folders, PRISTAR_processing,
       procedure_order = procedure_order,
       n_threads = n_threads,
       pristar_version = pristar_version,
       save_steps = save_steps,
       shift_y = shift_y,
       shift_x = shift_x,
       prisma_res = prisma_res,
       target_epsg = target_epsg,
       coreg_band_db = coreg_band_db,
       aod_fixed = aod_fixed,
       dtm_path = dtm_path,
       full_230_bands = full_230_bands,
       aoi_path = aoi_path,
       wopt = wopt)

