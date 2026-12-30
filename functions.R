#input_output_folder_structure_creation ----
get_prisma_date <- function(prisma_image_path){
  date <- hdf5r::h5attributes(hdf5r::h5file(prisma_image_path))$Product_StartTime
  return(data.frame(prisma_image_path = prisma_image_path, prs_date = as.Date(date)))
}

get_s2_date <- function(s2_image_path){
  date <- substring(strsplit(basename(s2_image_path),"_")[[1]][[3]],"1","8")
  return(data.frame(s2_image_path = s2_image_path, s2_date = as.Date(date,format= "%Y%m%d")))
}

get_closest_s2_date <- function(prisma_date,all_s2_dates){
  
  diff_date <- abs(as.Date(unlist(all_s2_dates))-prisma_date)
  return(all_s2_dates[which(diff_date == min(diff_date))][[1]])
}

try_read_vector <- function(x){
  return(tryCatch(sf::st_read(x), error = function(e){NULL}))
}

try_read_raster <- function(x){
  return(tryCatch(terra::rast(x), error = function(e){NULL}))
}

folder_structure_creation <- function(INPUTFOLDER, OUTPUTFOLDER){
  all_files <- list.files(path = INPUTFOLDER, full.names = T)
  
  prisma_images <- list.files(pattern = "^PRS.*\\.he5$", path = INPUTFOLDER,
                              full.names = T)
  
  sentinel_images <- list.files(pattern = glob2rx("S2*.zip$"), path = INPUTFOLDER, ignore.case = T,
                                full.names = T)
  
  not_images <- all_files[!all_files %in% c(prisma_images,sentinel_images)]
  
  AOI <- lapply(not_images,try_read_vector)
  
  AOI[sapply(AOI, is.null)] <- NULL
  
  DTM <- lapply(not_images,try_read_raster)
  
  DTM[sapply(DTM, is.null)] <- NULL
  
  if(length(AOI) != 1){
    stop("Put only 1 vector file in the input folder")
  }
  
  if(length(DTM) != 1){
    stop("Put only 1 raster DTM file in the input folder (any raster in the input folder will be interpreted as DTM file")
  }
  
  DTM <- DTM[[1]]
  AOI <- AOI[[1]]
  
  prisma_dates <- lapply(prisma_images,get_prisma_date) |> tidytable::bind_rows()
  sentinel_dates <- lapply(sentinel_images,get_s2_date) |> tidytable::bind_rows()
  db_prs_s2 <- prisma_dates |>
    tidytable::rowwise() |>
    tidytable::mutate(s2_date = get_closest_s2_date(prisma_date = prs_date, all_s2_dates = sentinel_dates$s2_date)) |>
    tidytable::ungroup() |>
    tidytable::left_join(sentinel_dates) 
  
  for(i in 1:nrow(db_prs_s2)){
    i_folder <- paste0(OUTPUTFOLDER,"/",gsub("-","",db_prs_s2[i]$prs_date))
    dir.create(i_folder)
    file.copy(from = db_prs_s2[i]$prisma_image_path, to = i_folder, copy.mode = F)
    unzip(db_prs_s2[i]$s2_image_path, exdir = paste0(i_folder,"/",tools::file_path_sans_ext(basename(db_prs_s2[i]$s2_image_path))))
  }
  
  sf::st_write(obj = AOI, dsn = paste0(OUTPUTFOLDER,"/AOI.gpkg"))
  terra::writeRaster(x = DTM, filename = paste0(OUTPUTFOLDER,"/DTM.tif"))
}

#_____________________________________________________________________
#check_consistency ----
#_____________________________________________________________________
check_consistency <- function(procedure_order
                              ){
  continue <- T
  er <- NULL
  
  if("inject" %in% procedure_order){
    if(procedure_order[[1]] != "inject"){
      er <- 0
      continue <- F
      stop("Inject must be the first parameter of this sequence.")
    }
    
    if(length(procedure_order) > 1){
      if(procedure_order[[2]] != "read"){
        er <- 1
        continue <- F
        stop("Read must appear after injection.")
      }
    }
  }else{
    if(procedure_order[[1]] != "read"){
      er <-  2
      continue <- F
      stop("Read must be the first parameter of this sequence.")
    }
  }
  
  return(continue)
}


#_____________________________________________________________________
#identify_product_type ----
#_____________________________________________________________________
identify_product_type <- function(he5_path
                                  ){
  if(!identical(he5_path,character(0)))
  {
    if(grepl("injected",base::basename(he5_path))){
      product_type <- "L0"
    }else{
      product_type <- base::substring(base::basename(he5_path),5,6)
    }
  }else{
    product_type <- base::substring(base::basename(he5_path),5,6)
  }
  
  return(product_type)
}

#_____________________________________________________________________
#check_folder_chain ----
#_____________________________________________________________________
check_folder_chain <- function(name_of_current_output_folder, 
                               out_folder, 
                               current_operation
                               ){
  if(name_of_current_output_folder == ""){
    name_of_current_output_folder <- paste(out_folder,current_operation, sep= "/")
  }else{
    out_folder <- name_of_current_output_folder
    name_of_current_output_folder <- paste0(name_of_current_output_folder,"_",current_operation)
  }
  
  base::dir.create(name_of_current_output_folder, recursive = T, showWarnings = F)
  
  return(name_of_current_output_folder)
}

#_____________________________________________________________________
#prismaread ----
#_____________________________________________________________________
prismaread_function <- function(product_type, 
                                he5_path, 
                                unchained_out_folder,
                                root_folder
                                ){
  
  if(product_type == "L1"){
    CLOUD <- T
    ATCOR <- T
    ANGLES <- T
    LATLON <- T
  }
  if(product_type == "L2"){
    CLOUD <- F
    ATCOR <- F
    ANGLES <- T
    LATLON <- T
  }
  
  prismaread::pr_convert(
    ANGLES = ANGLES,
    in_file = he5_path,
    out_folder = unchained_out_folder,
    out_format = "GTiff",
    base_georef = T,
    VNIR = F,
    SWIR = F,
    FULL = T,
    fill_gaps = T,
    source = "HCO",
    join_priority = "SWIR",
    LATLON = LATLON,
    PAN = F,
    CLOUD = T,
    overwrite = T,
    ATCOR = T
  )
  
  angle_file_path <- base::list.files(path = unchained_out_folder, pattern = "\\HCO.ang$", full.names = T, recursive = F)
  atcor_parameters(angle_file_path = angle_file_path, root_folder = root_folder, product_type = product_type)
  
}

atcor_parameters <- function(angle_file_path,
                             root_folder,
                             product_type
                             ){
  
  # prismaread_angle_file <- utils::read.table(angle_file_path, header =T)
  
  cat(x = root_folder,
      file = '/config_folder/angle_config.txt')
  
  #readLines('/config_folder/angle_config.txt')
  # product_type_s = substring(basename(angle_file_path),5,7)
  
  # if(product_type == "L1"){
  #   PRISMA_angle_command <- base::paste0("python"," ","/config_folder/PRISMA_angle.py")
  # }else if(product_type == "L2" & product_type_s == "L2D"){
  #   PRISMA_angle_command <- base::paste0("python"," ","/config_folder/PRISMA_angle_L2D.py")
  # }else if(product_type == "L2" & product_type_s == "L2C"){
  #   PRISMA_angle_command <- base::paste0("python"," ","/config_folder/PRISMA_angle_L2C.py")
  # }else{
  #   stop("No L1,L2C,L2D valid H5 file passed")
  # }
  
  if(product_type == "L1"){
    PRISMA_angle_command <- base::paste0("python"," ","/config_folder/PRISMA_angle_L1.py")
    
    res <- dockernet_call(dockername = "arosics", 
                          command = PRISMA_angle_command)
    
    var <- res$stdout
    
    sensor_zenith <- gsub("\\)","",gsub("\\(","",strsplit(x = strsplit(var,",")[[1]][[1]], "float64")[[1]][[2]]))
    
    sensor_azimuth <- gsub("\\)","",gsub("\\(","",strsplit(x = strsplit(var,",")[[1]][[2]], "float64")[[1]][[2]]))
    
    slant_path <- gsub(" ","", gsub("\n","",gsub("\\)","",gsub("\\(","",strsplit(x = strsplit(var,",")[[1]][[3]], "float64")[[1]][[2]]))))
    
    sun_azimuth <- gsub(" ", "", gsub("\n","",gsub("\\)","",gsub("\\(","",strsplit(x = strsplit(var,",")[[1]][[4]], "float64")[[1]][[2]]))))
    
    sun_zenith <- gsub(" ","",gsub("\n","",gsub("\\)","",gsub("\\(","",strsplit(x = strsplit(var,",")[[1]][[5]], "float64")[[1]][[2]]))))
    
    date <- gsub("b'","",gsub(" ","",gsub("\n","",gsub("\\)","",gsub("\\(","",strsplit(x = strsplit(var,",")[[1]][[6]], "float64")[[1]][[2]])))))
  }
  
  if(product_type == "L2"){
    PRISMA_angle_command <- base::paste0("python"," ","/config_folder/PRISMA_angle_L2.py")
    
    res <- dockernet_call(dockername = "arosics", 
                          command = PRISMA_angle_command)
    
    var <- res$stdout
    
    sun_azimuth <- strsplit(x = var, split = "\n")[[1]][[2]]
    
    sun_zenith <- strsplit(x = var, split = "\n")[[1]][[4]]
    
    sensor_azimuth <- strsplit(x = var, split = "\n")[[1]][[6]]
    
    sensor_zenith <- strsplit(x = var, split = "\n")[[1]][[8]]
    
    slant_path = NA
    
    date <- gsub("b'","",strsplit(x = var, split = "\n")[[1]][[10]])
  }
  
  prismaread_angle_file <- data.table::data.table(sensor_azimuth = as.numeric(sensor_azimuth),
                                                  sensor_zenith = as.numeric(sensor_zenith),
                                                  sun_azimuth = as.numeric(sun_azimuth), 
                                                  sun_zenith = as.numeric(sun_zenith), 
                                                  slant_path = as.numeric(slant_path),
                                                  date = as.character(date)) |>
    tidytable::as_tidytable()
  
  if(prismaread_angle_file$sensor_azimuth < 0){
    warning("Warning: sensor_azimuth lower than zero. Correct to [0,360]")
    prismaread_angle_file$sensor_azimuth <- 360 + prismaread_angle_file$sensor_azimuth
  }
  
  suppressWarnings(dir.create(paste0(base::dirname(angle_file_path),"/ATCOR/")))
  
  write.table(prismaread_angle_file,paste0(base::dirname(angle_file_path),"/ATCOR/all_angles_file.csv"), 
              quote = F, 
              row.names = F,
              append = F,
              sep = ",")
  
  print("Please read the ATCOR_readme.txt file for info on angles.")
  
  atcor_readme <- "Azimuth angles range = [0,360]Deg clockwise positive respect the True North. Zenith angles range = [0,90]Deg. Slant path is the distance between satellite and target center in meters"
  
  write(atcor_readme,paste0(base::dirname(angle_file_path),"/ATCOR/atcor_readme.txt"))
}

#_____________________________________________________________________
#isofit atmospheric correction ----
#_____________________________________________________________________
isofit_atcor <- function(output_file_path,
                         input_file_path, 
                         PRISMA_wvl_info, 
                         root_folder,
                         n_threads,
                         PRISMA_angle_info,
                         aod_fixed){
  #####################
  ####### Creation of RDN file
  #####################
  
  #read the file in GTiff format #REMOVE CLOUD MASK
  raster_read <- terra::rast(input_file_path, lyrs = c(1:230))
  
  #convert in ENVI format
  rdn_file_path <- paste0(base::dirname(output_file_path),"/",gsub("_L1_","",gsub("*.tif$","_rdn",basename(input_file_path))))
  terra::writeRaster(raster_read/10, #convert the radiance units https://github.com/emanuelespiritowork/PRISTAR-GEOSPEC/issues/43
                     rdn_file_path,
                     overwrite = T,
                     # gdal = "ENVI",
                     filetype = "ENVI",
                     NAflag = -9999)
  #fill the hdr with metadata
  band_names <- PRISMA_wvl_info$band
  band_wl <- PRISMA_wvl_info$wl
  band_fwhm <- PRISMA_wvl_info$fwhm
  
  
  
  rdn_hdr_file_path <- paste0(rdn_file_path,".hdr")
  
  cat(paste0("band names = {",paste0("B",band_names, collapse = ", "), "}"),
      file = rdn_hdr_file_path,
      append = T)
  
  cat("\n", paste0("wavelength = {",paste0(band_wl, collapse = ", "), "}"),
      file = rdn_hdr_file_path,
      append = T)
  
  cat("\n", paste0("wavelength units = Nanometers"),
      file = rdn_hdr_file_path,
      append = T)
  
  cat("\n", paste0("fwhm = {",paste0(band_fwhm, collapse = ", "), "}"),
      file = rdn_hdr_file_path,
      append = T)
  
  #remove the xml file
  file.remove(list.files(base::dirname(output_file_path),
                         pattern = "*.xml$",
                         full.names = T))
  
  #####################
  ####### Creation of LOC file
  #####################
  raster_read_wgs <- terra::project(raster_read, "+init=EPSG:4326")
  longitude_wgs <- terra::init(raster_read_wgs, "x")
  latitude_wgs <- terra::init(raster_read_wgs, "y")
  
  longitude <- terra::project(longitude_wgs, terra::crs(raster_read))
  latitude <- terra::project(latitude_wgs, terra::crs(raster_read))
  
  longitude_resample <- terra::resample(longitude, raster_read)
  longitude_crop <- terra::crop(longitude_resample, raster_read)
  longitude_mask <- terra::mask(longitude_crop, raster_read[[1]])
  
  latitude_resample <- terra::resample(latitude, raster_read)
  latitude_crop <- terra::crop(latitude_resample, raster_read)
  latitude_mask <- terra::mask(latitude_crop, raster_read[[1]])
  
  dem_folder <- "/config_folder/DEM"
  
  dtm <- terra::rast(list.files(path = dem_folder,
                                pattern = "dtm",
                                full.names = T,
                                recursive = F))
  
  
  dtm_resample <- terra::resample(dtm, raster_read)
  dtm_crop <- terra::crop(dtm_resample, raster_read)
  dtm_mask <- terra::mask(dtm_crop, raster_read[[1]])
  
  loc_raster <- c(longitude_mask, 
                  latitude_mask,
                  dtm_mask)
  
  loc_file_path <- paste0(base::dirname(output_file_path),"/",gsub("_L1_","",gsub("*.tif$","_loc",basename(input_file_path))))
  terra::writeRaster(loc_raster,
                     loc_file_path,
                     overwrite = T,
                     filetype = "ENVI",
                     NAflag = -9999)
  
  file.remove(list.files(base::dirname(output_file_path),
                         pattern = "*.xml$",
                         full.names = T))
  
  #####################
  ####### Creation of OBS file
  #####################
  
  #NAN presenti in slant 
  slant_path <- terra::rast(raster_read[[1]], 
                        vals = PRISMA_angle_info$slant_path,
                        names = "slant_path")
  
  slant_path_resample <- terra::resample(slant_path, raster_read)
  slant_path_crop <- terra::crop(slant_path_resample, raster_read)
  slant_path_mask <- terra::mask(slant_path_crop, raster_read[[1]])
  
  sunzen <- terra::rast(raster_read[[1]], 
                              vals = PRISMA_angle_info$sun_zenith,
                              names = "sunzen")
  
  sunzen_resample <- terra::resample(sunzen, raster_read)
  sunzen_crop <- terra::crop(sunzen_resample, raster_read)
  sunzen_mask <- terra::mask(sunzen_crop, raster_read[[1]])
  
  sunaz <- terra::rast(raster_read[[1]], 
                       vals = PRISMA_angle_info$sun_azimuth,
                       names = "sunaz")
  
  sunaz_resample <- terra::resample(sunaz, raster_read)
  sunaz_crop <- terra::crop(sunaz_resample, raster_read)
  sunaz_mask <- terra::mask(sunaz_crop, raster_read[[1]])
  
  senaz <- terra::rast(raster_read[[1]], 
                       vals = PRISMA_angle_info$sensor_azimuth,
                       names = "senaz")
  
  senaz_resample <- terra::resample(senaz, raster_read)
  senaz_crop <- terra::crop(senaz_resample, raster_read)
  senaz_mask <- terra::mask(senaz_crop, raster_read[[1]])
  
  senzen <- terra::rast(raster_read[[1]], 
                        vals = PRISMA_angle_info$sensor_zenith,
                        names = "senzen")
  
  senzen_resample <- terra::resample(senzen, raster_read)
  senzen_crop <- terra::crop(senzen_resample, raster_read)
  senzen_mask <- terra::mask(senzen_crop, raster_read[[1]])
  
  utc <- terra::rast(raster_read[[1]], 
                        vals = lubridate::hour(as.POSIXct(gsub("T", " ",PRISMA_angle_info$date))) + 1/60 * lubridate::minute(as.POSIXct(gsub("T", " ",PRISMA_angle_info$date))) + 1/3600 *  lubridate::second(as.POSIXct(gsub("T", " ",PRISMA_angle_info$date))),
                        names = "utc")
  
  utc_resample <- terra::resample(utc, raster_read)
  utc_crop <- terra::crop(utc_resample, raster_read)
  utc_mask <- terra::mask(utc_crop, raster_read[[1]])
  
  aspect <- terra::rast(list.files(path = dem_folder,
                                   pattern = "aspect",
                                   full.names = T,
                                   recursive = F))
  
  aspect_resample <- terra::resample(aspect, raster_read)
  aspect_crop <- terra::crop(aspect_resample, raster_read)
  aspect_mask <- terra::mask(aspect_crop, raster_read[[1]])
  
  slope <- terra::rast(list.files(path = dem_folder,
                                  pattern = "slope",
                                  full.names = T,
                                  recursive = F))
  
  slope_resample <- terra::resample(slope, raster_read)
  slope_crop <- terra::crop(slope_resample, raster_read)
  slope_mask <- terra::mask(slope_crop, raster_read[[1]])
  
  cos_phase_mask <- cos(sunzen_mask) * cos(senzen_mask) + sin(sunzen_mask) * sin(senzen_mask) * cos(sunaz_mask - senaz_mask)
  phase_mask <- acos(cos_phase_mask)
  phase_deg_mask <- phase_mask * 180 / pi
  names(phase_deg_mask) <- "phase_deg"
  
  cos_local_solar_ill_angle_mask <- cos(sunzen_mask) * cos(slope_mask) + sin(sunzen_mask) * sin(slope_mask) * cos(sunaz_mask - aspect_mask)
  names(cos_local_solar_ill_angle_mask) <- "cos(i)"
  
  #approximate based on ESA computation. To search the same method used by ASI to compute earth sun distance
  earth_sun_distance <- satellite::calcEarthSunDist(date = as.Date(as.POSIXct(gsub("T", " ",PRISMA_angle_info$date))), formula = "ESA")
  earth_sun_distance_raster <- terra::rast(raster_read[[1]],
                                           vals = earth_sun_distance,
                                           names = "earth_sun_distance")
  earth_sun_distance_resample <- terra::resample(earth_sun_distance_raster, raster_read)
  earth_sun_distance_crop <- terra::crop(earth_sun_distance_resample, raster_read)
  earth_sun_distance_mask <- terra::mask(earth_sun_distance_crop, raster_read[[1]])
  
  obs_raster <- c(slant_path_mask, 
                  senaz_mask,
                  senzen_mask,
                  sunaz_mask,
                  sunzen_mask,
                  phase_deg_mask,
                  slope_mask,
                  aspect_mask,
                  cos_local_solar_ill_angle_mask,
                  utc_mask,
                  earth_sun_distance_mask) 
  
  obs_file_path <- paste0(base::dirname(output_file_path),"/",gsub("_L1_","",gsub("*.tif$","_obs",basename(input_file_path))))
  terra::writeRaster(obs_raster,
                     obs_file_path,
                     overwrite = T,
                     filetype = "ENVI",
                     NAflag = -9999)
  
  file.remove(list.files(base::dirname(output_file_path),
                         pattern = "*.xml$",
                         full.names = T))
  #####################
  ####### Renaming files for isofit
  #####################
  #remove .envi extension
  
  #change name from PRS_L1_YYYYMMDDTHHMMSS to PRSYYYYMMDDTHHMMSS
  
  
  #####################
  ####### Running isofit
  #####################
  if(aod_fixed){
    isofit_command <- sprintf(
      "isofit apply_oe %s %s %s %s ang --surface_path %s --emulator_base $(isofit path srtmnet --key file) --n_cores %d --analytical_line --segmentation_size 40 --aerosol_climatology_path /config_folder/isofit_aod_config.json ",
      rdn_file_path, 
      loc_file_path, 
      obs_file_path, 
      paste0(base::dirname(output_file_path),"/results"),
      "/config_folder/surface_20240103_enmap_OG.json",
      n_threads)
  }else{
    isofit_command <- sprintf(
      "isofit apply_oe %s %s %s %s ang --surface_path %s --emulator_base $(isofit path srtmnet --key file) --n_cores %d --analytical_line --segmentation_size 40",
      rdn_file_path, 
      loc_file_path, 
      obs_file_path, 
      paste0(base::dirname(output_file_path),"/results"),
      "/config_folder/surface_20240103_enmap_OG.json",
      n_threads)
  }
  
  res <- dockernet_call(dockername = "isofit",
                        command = isofit_command)
  
  dir.create(paste0(base::dirname(output_file_path),"/results"))
  
  write(x = res$stderr, paste0(base::dirname(output_file_path),"/results/log.txt"))
  
  #the header of the output ENVI file lacks the geographic coordinates that we can steal from rdn file
  
  new_header <- read_ENVI_header(header_path = rdn_hdr_file_path)
  
  # file_to_copy <- terra::rast(paste0(dirname(output_file_path),"/results/output/",strsplit(x = basename(rdn_file_path), split = "_")[[1]][[1]],"_rfl"))
  # 
  # terra::writeRaster(x = file_to_copy,
  #                    filename = gsub("*.tif$",".envi",output_file_path),
  #                    overwrite = T)
  
  file.copy(from = paste0(dirname(output_file_path),"/results/output/",strsplit(x = basename(rdn_file_path), split = "_")[[1]][[1]],"_rfl"),
            to = gsub("*.tif$","",output_file_path),
            copy.mode = F)
  
  file.copy(from = paste0(dirname(output_file_path),"/results/output/",strsplit(x = basename(rdn_file_path), split = "_")[[1]][[1]],"_rfl.hdr"),
            to = gsub("*.tif$",".hdr",output_file_path),
            copy.mode = F)
  
  # file.copy(from = paste0(dirname(output_file_path),"/results/output/",strsplit(x = basename(rdn_file_path), split = "_")[[1]][[1]],"_h2o.hdr"),
  #           to = dirname(gsub("*.tif$",".hdr",output_file_path)))
  
  # file.access(paste0(dirname(output_file_path),"/results/output/",strsplit(x = basename(rdn_file_path), split = "_")[[1]][[1]],"_rfl"), 4)
  # 
  # file.access(paste0(dirname(output_file_path),"/results/output/",strsplit(x = basename(rdn_file_path), split = "_")[[1]][[1]],"_rfl.hdr"), 4)
  # 
  # file.access(paste0(dirname(output_file_path),"/results/output/",strsplit(x = basename(rdn_file_path), split = "_")[[1]][[1]],"_h2o.hdr"), 4)
  # 
  # system()
  
  # file.copy(from = paste0(dirname(output_file_path),"/results/output/",strsplit(x = basename(rdn_file_path), split = "_")[[1]][[1]],"_h20.hdr"),
  #           to = paste0(dirname(output_file_path),"/results/output/",strsplit(x = basename(rdn_file_path), split = "_")[[1]][[1]],"_rfl.hdr"))
  
  old_header <- read_ENVI_header(header_path = gsub("*.tif$",".hdr",output_file_path))
  # old_header <- read_ENVI_header(header_path = paste0(dirname(output_file_path),"/results/output/",strsplit(x = basename(rdn_file_path), split = "_")[[1]][[1]],"_rfl.hdr"))
  
  file.remove(gsub("*.tif$",".hdr",output_file_path))
  
  old_header <- old_header[!grepl(x = old_header,
                                  pattern = "map info")]
  
  old_header <- old_header[!grepl(x = old_header,
                    pattern = "band names")]
  
  old_header <- old_header[!grepl(x = old_header,
                                  pattern = "bbl")]
  
  old_header <- old_header[!grepl(x = old_header,
                                  pattern = "wavelength")]
  
  old_header <- old_header[!grepl(x = old_header,
                                  pattern = "fwhm")]
  
  map_info <- new_header[grepl(x = new_header,
        pattern = "map info")]
  
  band_names <- new_header[grepl(x = new_header,
                                          pattern = "band names")]
  
  band_names <- band_names[grepl(pattern = "B", x = band_names)]
  
  wavelengths <- new_header[grepl(x = new_header,
                                             pattern = "wavelength")]
  
  fwhm <- new_header[grepl(x = new_header,
                                      pattern = "fwhm")]
  
  CRS <- new_header[grepl(x = new_header,
                                      pattern = "coordinate system")]
  
  writeLines(old_header, 
      con = gsub("*.tif$",".hdr",output_file_path))
  
  cat(c(map_info,"\n"), 
      file = gsub("*.tif$",".hdr",output_file_path),
      append = T)
  
  cat(c(paste0(band_names, collapse = "\n"),"\n"), 
      file = gsub("*.tif$",".hdr",output_file_path),
      append = T)
  
  cat(c(paste0(wavelengths, collapse = "\n"), "\n"),
      file = gsub("*.tif$",".hdr",output_file_path),
      append = T)
  
  cat(c(paste0(fwhm, collapse = "\n"),"\n"),
      file = gsub("*.tif$",".hdr",output_file_path),
      append = T)
  
  cat(c(paste0(CRS, collapse = "\n"), "\n"),
      file = gsub("*.tif$",".hdr",output_file_path),
      append = T)
  
  envi_file_read <- terra::rast(gsub("*.tif$","",output_file_path))
  
  envi_file_mask <- terra::mask(x = envi_file_read, 
                                mask = raster_read)
  
  
  terra::writeRaster(x = envi_file_mask,
                       filename = output_file_path,
                       overwrite = T)
  
  file.remove(gsub("*.tif$","",output_file_path))
  # file.remove(gsub("*.tif$",".hdr",output_file_path))
  file.remove(list.files(path = dirname(output_file_path),
                         pattern = "*.xml$",
                         full.names = T))
}

run_ISOFIT <- function(rdn, loc, obs, out_dir) {
  cmd <- 
  system(cmd)  # blocks until done
}

#_____________________________________________________________________
#cloud mask ----
#_____________________________________________________________________
cloud_mask <- function(cloud_path, 
                       full_path
                       ){
  cloud <- terra::rast(cloud_path)
  cloud <- terra::subst(cloud, NA, 1)
  # terra::plot(cloud, range = c(0,1))
  
  cloud_dil <- spatialist::erodil_raster(raster = cloud, 
                                         width = c(3,3), 
                                         type = "box", 
                                         erosion = T, 
                                         dilation = T,
                                         erosion_first = T, 
                                         nt = 1)
  
  # terra::plot(cloud_dil)
  
  # full <- terra::rast(full_path)
  
  # terra::add(full) <- cloud_dil
  
  # terra::writeRaster(x = full, 
  #                    filename = base::gsub("*.tif$","_CLD.tif",full_path),
  #                    # wopt = base::list(gdal = c("COMPRESS=LZW", "TILED=YES")),
  #                    overwrite = T
  #                    )
  
  terra::writeRaster(x = cloud_dil, 
                     filename = base::gsub("*FULL.tif$","cloudmask.tif",full_path),
                     # wopt = base::list(gdal = c("COMPRESS=LZW", "TILED=YES")),
                     overwrite = T
  )
  
  file.remove(list.files(path = dirname(full_path),
                         pattern = "*.xml$",
                         full.names = T))
}

#_____________________________________________________________________
#coreg ----
#_____________________________________________________________________
predicted <- function(linear_model,
                      x,
                      y,
                      z
                      ){
  coefficients <- linear_model$coefficients
  num_coefficients <- as.numeric(coefficients)
  numerator <- num_coefficients[1] + num_coefficients[2]*x + num_coefficients[3]*y + num_coefficients[4]*z +
    num_coefficients[5]*x*y + num_coefficients[6]*x*z + num_coefficients[7]*y*z + num_coefficients[8]*x^2 + 
    num_coefficients[9]*y^2 + num_coefficients[10]*z^2
  denominator <- 1 - (num_coefficients[11]*x + num_coefficients[12]*y + num_coefficients[13]*z + 
                        num_coefficients[14] * x*y + num_coefficients[15]*x*z + num_coefficients[16]*y*z + 
                        num_coefficients[17] * x^2 + num_coefficients[18]*y^2 + num_coefficients[19]*z^2)
  return(numerator/denominator)
}

# coregistration_to_s2 <- function(s2_path,
#                                  input_file_path,
#                                  output_file_path,
#                                  dem,
#                                  dem_path,
#                                  product_type,
#                                  PRS_band_for_coreg,
#                                  shift = F, 
#                                  shift_x = 0, 
#                                  shift_y = 0
#                                  ){
#   #create single layer image to coregister and change crs to EPSG:32632
#   coreg_proj_path <- gsub("*.tif$","_proj.tif",input_file_path)
#   coreg_proj_path_52 <- base::gsub("proj","proj_52",coreg_proj_path)
#   
#   target_epsg <- paste0("epsg:",terra::crs(terra::rast(s2_path),T,T,T)[3]$code)
#   
#   #project_dem if needed
#   if(dem){
#     dem_file <- terra::rast(dem_path)
#     if(paste0("epsg:",terra::crs(dem_file, describe = T)$code) != target_epsg){
#       reproject <- terra::project(dem_file, y = target_epsg)
#       file.remove(dem_path)
#       dem_path <- gsub(".tif","_reprojected.tif",dem_path)
#       terra::writeRaster(x = reproject,
#                          filename = dem_path,
#                          # wopt = base::list(gdal = c("COMPRESS=LZW", "TILED=YES")),
#                          overwrite=T
#       )
#     }
#   }
#   
#   
#   prisma_projected <- terra::project(x = terra::rast(input_file_path),
#                                      y = target_epsg,
#                                      method = "near",
#                                      threads = T)
#   
#   prisma_projected_52 <- terra::subset(x = prisma_projected, 
#                                        subset = as.numeric(PRS_band_for_coreg))
#   
#   if(shift){
#     print("shift for all bands")
#     shifted <- terra::shift(x = prisma_projected,
#                              dx = shift_x,
#                              dy = shift_y)
#     
#     terra::writeRaster(x = shifted, 
#                        # wopt = base::list(gdal = c("COMPRESS=LZW", "TILED=YES")),
#                        filename = gsub("*.tif$","_traslated.tif",coreg_proj_path),
#                        overwrite = T
#                        )
#     
#     coreg_proj_path <- gsub("*.tif$","_traslated.tif",coreg_proj_path)
#     
#     print("shift for 52 band")
#     shifted <- terra::shift(x = prisma_projected_52,
#                              dx = shift_x,
#                              dy = shift_y)
#     
#     terra::writeRaster(x = shifted, 
#                        # wopt = base::list(gdal = c("COMPRESS=LZW", "TILED=YES")),
#                        filename = gsub("*.tif$","_traslated.tif",coreg_proj_path_52),
#                        overwrite = T
#                        )
#     
#     coreg_proj_path_52 <- gsub("*.tif$","_traslated.tif",coreg_proj_path_52)
#     
#     
#   }else{
#     terra::writeRaster(x = prisma_projected, 
#                        filename = coreg_proj_path,
#                        # wopt = base::list(gdal = c("COMPRESS=LZW", "TILED=YES")),
#                        overwrite = T
#                        )
#     
#     terra::writeRaster(x = prisma_projected_52, 
#                        filename = coreg_proj_path_52,
#                        # wopt = base::list(gdal = c("COMPRESS=LZW", "TILED=YES")),
#                        overwrite = T)
#   }
#   
#   # set arguments
#   single_band_reference_image <- s2_path
#   single_band_image_to_coregister <- coreg_proj_path_52
#   multiband_image_to_coregister <- coreg_proj_path
#   if(product_type == "L0"){
#     arosics_local_path <- base::paste0("python"," ","/config_folder/arosics_local_L0.py")
#   }else{
#     arosics_local_path <- base::paste0("python"," ","/config_folder/arosics_local.py")
#   }
#   
#   output_directory <- base::dirname(output_file_path)
# 
#   # setup AROSICS run command
#   #IMPROVE: potrei usare AROSICS da riga di comando?
#   arosics_run_command <- base::paste(arosics_local_path, "-v -r", single_band_reference_image, "-t", single_band_image_to_coregister, "-l", base::normalizePath(path=base::paste(output_directory, "/", "AROSICS_coregistration_info.json", sep=""), winslash="/", mustWork=FALSE), "-m", base::normalizePath(path=base::paste(output_directory, "/", "GCP.txt", sep=""), winslash="/", mustWork=FALSE), "-g", base::normalizePath(path=base::paste(output_directory, "/", "points.gpkg", sep=""), winslash="/", mustWork=FALSE), sep=" ")
#   # run AROSICS to get GCPs
#   
#   res <- dockernet_call(dockername = "arosics", 
#                         command = arosics_run_command)
#   
#   invisible(gc())
#   
#   # base::system(arosics_run_command)
#   
#   # import GCPs
#   #gcp_lines <- base::readLines(con=base::normalizePath(path=base::paste(output_directory, "/", "GCP.txt", sep=""), winslash="/", mustWork=FALSE))
#   # generate GCP line to be used in GDAL
#   
#   # if(product_type == "L0"){
#   #   #remove gcp outside the boundary of the image
#   #   # gcp_all <- terra::extract(x = terra::rast(coreg_proj_path_52),
#   #   #                y = terra::vect(base::normalizePath(path=base::paste(output_directory, "/", "points.gpkg", sep=""), winslash="/", mustWork=FALSE)),
#   #   #                ID = F,
#   #   #                bind = T) 
#   #   #not correct because we need to use satellite coordinates
#   #   vect <- terra::vect(base::normalizePath(path=base::paste(output_directory, "/", "points.gpkg", sep=""), winslash="/", mustWork=FALSE))
#   #   proj_df <- as.data.frame(terra::rast(coreg_proj_path_52), xy = F, cells = T)  
#   #   library(tidytable)
#   #   rowcol <- tidyterra::as_coordinates(terra::rast(coreg_proj_path_52), as.raster = FALSE) |>
#   #     rename(cell = cellindex, row = rowindex, col = colindex) |>
#   #   #qui bisogna invertire le righe per fare in modo che dall'angolo in alto a sinistra 
#   #   #si passi all'angolo in basso a sinistra
#   #     group_by(col) |>
#   #     mutate(row_number = row_number()) |>
#   #     mutate(max_row_number = max(row_number)) |>
#   #     ungroup() |>
#   #     mutate(new_row = max_row_number - row) |>
#   #     select(-max_row_number,-row_number,-row) |>
#   #     rename(row = new_row) 
#   #     #group_by(row) |> #questo se devo invertire anche le x
#   #     #mutate(col_number = row_number()) |>
#   #     #mutate(max_col_number = max(col_number)) |>
#   #     #ungroup() |>
#   #     #mutate(new_col = max_col_number - col) |>
#   #     #select(-max_col_number,-col_number,-col) |>
#   #     #rename(col = new_col)
#   #   
#   #   proj_df_rowcol <- proj_df |> left_join(rowcol)
#   #   
#   #   library(tidytable)
#   #   col_name <- names(proj_df |> select(-cell))
#   #   gcp_spec <- proj_df_rowcol |> rename(value = any_of(col_name)) |>
#   #     filter(value > 0) |>
#   #     na.omit() |>
#   #     select(row,col) |>
#   #     rename(X_IM = col, Y_IM = row)
#   #   
#   #   #  filter(value > 0) 
#   #   # na.omit()
#   #   # select(any_of(x,y))
#   #   # left_join(vect)
#   #   # select(X_IM,Y_IM) => così tiro fuori gcp_spec
#   #   
#   #   # vect_names <- names(terra::vect(base::normalizePath(path=base::paste(output_directory, "/", "points.gpkg", sep=""), winslash="/", mustWork=FALSE)))
#   #   # col_name <- names(gcp_all)[!(names(gcp_all) %in% vect_names)]
#   #   # gcp_spec <- gcp_all |>
#   #   #   sf::st_as_sf() |>
#   #   #   tidytable::select(any_of(c("X_IM","Y_IM",col_name))) |>
#   #   #   rename(value = any_of(col_name)) |>
#   #   #   filter(value > 0) |>
#   #   #   na.omit() |>
#   #   #   select(-value)
#   #   
#   #   gcp_read <- read.csv(base::normalizePath(path=base::paste(output_directory, "/", "GCP.txt", sep=""), winslash="/", mustWork=FALSE), 
#   #                        sep = " ", 
#   #                        header = F) |>
#   #     rename(X_IM = V1, Y_IM = V2, X_PROJ = V3, Y_PROJ = V4) |>
#   #     left_join(gcp_spec,.) |>
#   #     na.omit()
#   #   
#   #   gcp_to_print <- terra::vect(x = gcp_read |> as.data.frame(),
#   #               geom = c("X_PROJ","Y_PROJ"),
#   #               crs = "epsg:32632")
#   #   
#   #   terra::writeVector(gcp_to_print, 
#   #                      base::normalizePath(path=base::paste(output_directory, "/", "points_sel.gpkg", sep=""), winslash="/", mustWork=FALSE),
#   #                      overwrite = T)
#   #   
#   #   write.table(gcp_read, base::normalizePath(path=base::paste(output_directory, "/", "GCP.txt", sep=""), winslash="/", mustWork=FALSE),
#   #               quote = F,
#   #               row.names = F,
#   #               col.names = F,
#   #               sep = " ",
#   #               append = F)
#   # }
#   
#   gcp_lines <- base::readLines(con=base::normalizePath(path=base::paste(output_directory, "/", "GCP.txt", sep=""), winslash="/", mustWork=FALSE))
#   
#   #add z coordinates to the GCP if there is a DEM
#   if(dem){
#     dem_projected <- terra::rast(dem_path)
#     # library(tidytable)
#     gcp_x_y <- read.table(text = as.character(gcp_lines), header = FALSE) |>
#       dplyr::rename(easting = V3, northing = V4) |>
#       dplyr::rename(X_map = V1, Y_map = V2) |>
#       tidytable::mutate(ID = row_number()) |>
#       data.table::as.data.table() |>
#       terra::vect(geom = c("easting", "northing"), crs = target_epsg, keepgeom = T)
#     
#     get_altitudes <- terra::extract(x = dem_projected, y = gcp_x_y, ID = T)
#     names(get_altitudes) <- c("ID","z")
#     gcp <- get_altitudes |> tidytable::left_join(gcp_x_y |> data.table::as.data.table(), by = "ID") |>
#       tidytable::select(-ID) |>
#       tidytable::select(X_map, Y_map, easting, northing, z) |>
#       data.table::as.data.table()
#     write.table(gcp,base::paste(output_directory, "/", "GCP.txt", sep=""), append = F, row.names = F, col.names = F)
#     list_gcp <- lapply( 1:nrow(gcp), function(n) {paste(as.character(gcp[n,]), collapse = " ")} )
#     gcp_args <- base::paste(base::paste("-gcp", list_gcp, sep=" "), collapse=" ")
#   }else{
#     gcp_args <- base::paste(base::paste("-gcp", gcp_lines, sep=" "), collapse=" ")
#   }
#   
#   #orthorectification function using second-order RPF with GCPs 
#   if(dem){
#     gcp_prova <- gcp |> tidytable::rename(j = X_map, i = Y_map, x = easting, y = northing) |> #HERE I revert (X,Y) to (i,j) since PRISMA is taking in descending orbit #LET USER CHOOSE
#       tidytable::mutate(x2 = x^2, y2 = y^2, z2 = z^2, xy = x*y, yz = y*z, xz = x*z)
#     
#     linear_model_i <- lm(i ~ x + y + z + xy + xz + yz + x2 + y2 + z2 + I(i*x) + I(i*y) + I(i*z) + I(i*xy) + I(i*xz) + I(i*yz) +
#                            I(i*x2) + I(i*y2) + I(i*z2), data = gcp_prova)
#     
#     linear_model_j <- lm(j ~ x + y + z + xy + xz + yz + x2 + y2 + z2 + I(j*x) + I(j*y) + I(j*z) + I(j*xy) + I(j*xz) + I(j*yz) +
#                            I(j*x2) + I(j*y2) + I(j*z2), data = gcp_prova)
#     
#     #####
#     #####get orthoprojection of PRISMA into S2 grid
#     #####
#     s2_raster <- terra::rast(s2_path)
#     # library(tidytable)
#     s2_df <- as.data.frame(s2_raster, xy =T)[,c(1,2)] |> tidytable::mutate(flag = row_number() %% 9) |>
#       tidytable::filter(flag == 0) |> tidytable::select(-flag) |> as.data.frame() 
#     rm(s2_raster)
#     invisible(gc())
#     terra::gdalCache(10000000000000)
#     terra::terraOptions(memmax = 24, memfrac = 0.9)
#     s2_grid_df_ext <- terra::extract(dem_projected, s2_df, xy = T) |> tidytable::select(-ID) 
#     colnames <- colnames(s2_grid_df_ext)[colnames(s2_grid_df_ext) != "x" & colnames(s2_grid_df_ext) != "y"]
#     s2_grid_df <- s2_grid_df_ext |> tidytable::rename(z = all_of(colnames))
#     rm(s2_grid_df_ext)
#     rm(s2_df)
#     invisible(gc())
#     s2_grid <- s2_grid_df |> tidytable::mutate(i = predicted(linear_model_i,x,y,z), j = predicted(linear_model_j,x,y,z))
#     rm(s2_grid_df)
#     invisible(gc())
#     
#     #filter the s2_grid by extent in the PRISMA image back
#     #then sample the PRISMA image back using nearest neighbor
#     PRISMA_grid_x_range <- nrow(prisma_projected)
#     PRISMA_grid_y_range <- ncol(prisma_projected)
#     s2_grid_filtered <- s2_grid |> 
#       tidytable::mutate(i = round(i), j = round(j)) |>
#       tidytable::filter(i > 0 & j > 0 & i < PRISMA_grid_x_range & j < PRISMA_grid_y_range) |>
#       tidytable::group_by(i,j) |>
#       tidytable::mutate(z_mean = mean(z), x_mean = mean(x), y_mean = mean(y)) |>
#       tidytable::ungroup() |>
#       tidytable::select(-x,-y,-z) |>
#       tidytable::rename(z = z_mean, x = x_mean, y = y_mean) |>
#       unique()
#     rm(s2_grid)
#     invisible(gc())
#     
#     
#     saveRDS(s2_grid_filtered, paste0(base::dirname(output_file_path),"/s2_grid_filtered.rds"))
#     #as.numeric(prisma_projected[raster::cellFromRowCol(prisma_projected, c(800,700,600), c(800,700,600))])
#     #s2_grid_filtered$value <- as.numeric(prisma_projected[raster::cellFromRowCol(prisma_projected, s2_grid_filtered$i, s2_grid_filtered$j)])
#     #s2_prova <- s2_grid_filtered |> filter(i > 800 & i < 820 & j > 800 & j < 820)
#     
#     #nome_colonna <- paste(colnames(s2_grid_sampled |> select(-x,-y)),"_mean", sep = "")
#     #nome_vecchio_colonna <- colnames(s2_grid_sampled |> select(-x,-y))
#     
#     #s2_grid_filtered <- s2_grid_filtered |> filter(i > 600 & i < 900 & j > 600 & j < 900)
#     ###############
#     s2_grid_spectra <- prisma_projected[raster::cellFromRowCol(prisma_projected, s2_grid_filtered$i, s2_grid_filtered$j)]
#     saveRDS(s2_grid_spectra,paste0(base::dirname(output_file_path),"/s2_grid_spectra.rds"))
#     invisible(gc())
#     s2_grid_sampled <- cbind(s2_grid_filtered$i,s2_grid_filtered$j,s2_grid_spectra) |>
#       tidytable::rename(i = any_of(c("s2_grid_filtered$i")), j = any_of(c("s2_grid_filtered$j"))) |>
#       tidytable::right_join(s2_grid_filtered) |>
#       tidytable::select(-i,-j,-z)
#     saveRDS(s2_grid_sampled,paste0(base::dirname(output_file_path),"/s2_grid_sampled.rds"))
#     rm(s2_grid_spectra)
#     rm(s2_grid_filtered)
#     invisible(gc())
#     #library(tidytable)
#     s2_grid_sampled <- readRDS(paste0(base::dirname(output_file_path),"/s2_grid_sampled.rds"))
#     s2_grid_sampled_dt <- s2_grid_sampled |> data.table::as.data.table() 
#     rm(s2_grid_sampled)
#     invisible(gc())
#     
#     #with all pixels
#     #empty_raster <- terra::rast(crs = target_epsg, extent = terra::ext(min(s2_grid_sampled_dt$x),max(s2_grid_sampled_dt$x),min(s2_grid_sampled_dt$y),max(s2_grid_sampled_dt$y)),
#     #                            resolution = c(30,30), nlyrs = 230)
#     
#     #with x y distribution
#     quantile <- 0.01
#     nlyrs <- terra::nlyr(prisma_projected)
#     empty_raster <- terra::rast(crs = target_epsg, extent = terra::ext(quantile(s2_grid_sampled_dt$x,quantile),quantile(s2_grid_sampled_dt$x,1-quantile),quantile(s2_grid_sampled_dt$y,quantile),quantile(s2_grid_sampled_dt$y,1-quantile)),
#                                 resolution = terra::res(prisma_projected), nlyrs = nlyrs)
#     
#     #empty_raster <- terra::rast(crs = target_epsg, extent = terra::ext(640000,645000,5170000,5180000),
#     #                            resolution = c(30,30), nlyrs = 230)
#     s2_grid_sampled_vect <- terra::vect(s2_grid_sampled_dt, crs = target_epsg, geom = c("x","y"))
#     
#     names <- colnames(s2_grid_sampled_dt)[colnames(s2_grid_sampled_dt) != "x" & colnames(s2_grid_sampled_dt) != "y"]#UPDATE: use not column position but names
#     rm(s2_grid_sampled_dt)
#     invisible(gc())
#     output_raster <- terra::rasterize(s2_grid_sampled_vect, empty_raster, field = names)
#     rm(s2_grid_sampled_vect)
#     rm(empty_raster)
#     invisible(gc())
#     #terra::writeRaster(output_raster, paste0(base::dirname(output_file_path),"/raster_not_focal.tif"), overwrite = T)
#     
#     #fill NA with bilinear value
#     output_focal <- terra::focal(output_raster, w=3, fun=mean, na.policy="only", na.rm=T) #FIX: use focal only if it finds at least two values 
#     output_focal_again <- terra::focal(output_focal, w=3, fun=mean, na.policy="only", na.rm=T)
#     rm(output_focal)
#     invisible(gc())
#     # output_file <- base::paste0(output_directory,"/",gsub(".tif","_ortho.tif",basename(input_file_path)))
#     # 
#     # out_file <- set_wvl_time(output_file_path = output_file,
#     #                        output_file = output_focal_again,
#     #                        wvl = all_wvl)
#     # 
#     terra::writeRaster(x = output_focal_again,
#                       filename = output_file_path,
#                       # wopt = base::list(gdal = c("COMPRESS=LZW", "TILED=YES")),
#                       overwrite = T
#                       )
#     
#     rm(output_focal_again)
#     invisible(gc())
#     
#     #s2_grid_x_range <- nrow(s2_raster)
#     #s2_grid_y_range <- ncol(s2_raster)
#     #s2_grid_number_of_cells <- s2_grid_x_range*s2_grid_y_range
#     #s2_grid_list_of_cells <- lapply(1:s2_grid_number_of_cells, function(pixel){raster::xyFromCell(s2_raster,pixel)})
#     
#       #raster::xyFromCell(dem_projected, raster::cellFromRowCol(dem_projected, 800, 800))
#     #file.remove(paste0(base::dirname(output_file_path),"/raster_not_focal.tif"))
#   }else{
#     # output_file <- base::paste0(output_directory,"/",gsub(".tif","_coreg.tif",basename(input_file_path)))
#     # create VRT with GCP
#     GDAL_VRT_run_command <- base::paste("gdal_translate -q -of VRT", gcp_args, multiband_image_to_coregister, base::normalizePath(path=base::paste(output_directory, "/", "multiband_file_with_GCP.vrt", sep=""), winslash="/", mustWork=FALSE), sep=" ")
#     writeLines(GDAL_VRT_run_command, base::paste(output_directory, "/", "GDAL_VRT_run_command.sh", sep=""))
#     cmd_gdal_translate <- paste0("sh ", base::paste(output_directory, "/", "GDAL_VRT_run_command.sh", sep=""))
#     
#     res <- dockernet_call(dockername = "arosics", 
#                           command = cmd_gdal_translate)
#     
#     # base::system(paste0("sh ", base::paste(output_directory, "/", "GDAL_VRT_run_command.sh", sep="")))
#     
#     #GDAL_VRT_run_command <- base::paste("gdal_translate -q -of VRT", gcp_args, multiband_image_to_coregister, base::normalizePath(path=base::paste(output_directory, "/", "multiband_file_with_GCP.vrt", sep=""), winslash="/", mustWork=FALSE), sep=" ")
#     #base::system(GDAL_VRT_run_command)
#     # warp input image using second order polynomial
#     GDAL_WARP_run_command <- base::paste("gdalwarp -q -of GTiff -r near -order 2 -tap -tr 30 30 -t_srs", target_epsg, base::normalizePath(path=base::paste(output_directory, "/", "multiband_file_with_GCP.vrt", sep=""), winslash="/", mustWork=TRUE), output_file_path, sep=" ")
#     
#     res <- dockernet_call(dockername = "arosics", 
#                           command = GDAL_WARP_run_command)
#     
#     # base::system(GDAL_WARP_run_command)
#   }
#   
#   
#   invisible(gc())
#   #AAAAA ALTRA IDEA: se utilizzassi prima i tie points come quota per fare correzione dem e poi usassi invece riconoscimento 2D?
#   #in questo modo prima correggo gli artefatti dovuti alla visualizzazione del satellite e poi coregistro le due immagini
#   
#   #convert DEM from geoid to ellipsoidal
#   #gdalwarp -s_srs "+proj=longlat +datum=WGS84 +no_defs +geoidgrids=/space/put_PRISMA_he5_and_S2_tif_here/DEM/egm96_15.gtx" -t_srs "+proj=longlat +datum=WGS84 +no_def" /space/put_PRISMA_he5_and_S2_tif_here/DEM/Senales_2024_02.tif /space/put_PRISMA_he5_and_S2_tif_here/DEM/Senales_2024_02_ellipsoid.tif
#   file.remove(coreg_proj_path_52)
#   file.remove(coreg_proj_path)
#   
# }

#get_footprint ----
# define function to get PRISMA image footprint from product metadata
get_footprint <- function(he5_path, product_type, root_folder){
  
  if(!file.exists(he5_path)){
    stop("Provided input file does not exist.")
  }
  
  # load required libraries
  if (!("hdf5r" %in% (.packages()))) {
    suppressPackageStartupMessages(library("hdf5r", character.only = TRUE, warn.conflicts = FALSE))
  }
  if (!("terra" %in% (.packages()))) {
    suppressPackageStartupMessages(library("terra", character.only = TRUE, warn.conflicts = FALSE))
  }
  
  # extract footprint coordinates
  if(product_type == "L2"){
    h5_file <- hdf5r::H5File$new(he5_path, mode = "r")
    ul_lat <- hdf5r::h5attr(h5_file, "Product_ULcorner_lat")
    ul_lon <- hdf5r::h5attr(h5_file, "Product_ULcorner_long")
    ur_lat <- hdf5r::h5attr(h5_file, "Product_URcorner_lat")
    ur_lon <- hdf5r::h5attr(h5_file, "Product_URcorner_long")
    lr_lat <- hdf5r::h5attr(h5_file, "Product_LRcorner_lat")
    lr_lon <- hdf5r::h5attr(h5_file, "Product_LRcorner_long")
    ll_lat <- hdf5r::h5attr(h5_file, "Product_LLcorner_lat")
    ll_lon <- hdf5r::h5attr(h5_file, "Product_LLcorner_long")
    h5_file$close_all()
  }
  
  if(product_type == "L1"){
    cat(x = root_folder,
        file = '/config_folder/angle_config.txt')
    PRISMA_footprint_command <-  base::paste0("python"," ","/config_folder/PRISMA_footprint_L1.py")
    
    res <- dockernet_call(dockername = "arosics", 
                            command = PRISMA_footprint_command)
    
    var <- res$stdout
    
    ul_lat <- strsplit(var, split = "\n")[[1]][[6]]
    ul_lon <- strsplit(var, split = "\n")[[1]][[14]]
    ur_lat <- strsplit(var, split = "\n")[[1]][[2]]
    ur_lon <- strsplit(var, split = "\n")[[1]][[10]]
    lr_lat <- strsplit(var, split = "\n")[[1]][[4]]
    lr_lon <- strsplit(var, split = "\n")[[1]][[12]]
    ll_lat <- strsplit(var, split = "\n")[[1]][[8]]
    ll_lon <- strsplit(var, split = "\n")[[1]][[16]]
  }
  
  # convert to spatial extent
  coords <- matrix(c(
    as.numeric(ul_lon), as.numeric(ul_lat),
    as.numeric(ur_lon), as.numeric(ur_lat),
    as.numeric(lr_lon), as.numeric(lr_lat),
    as.numeric(ll_lon), as.numeric(ll_lat),
    as.numeric(ul_lon), as.numeric(ul_lat)),
    ncol = 2, byrow = TRUE
  )
  
  footprint <- terra::vect(coords, type = "polygons", crs = "EPSG:4326")
  return(footprint)
}

#define_extent ----
# define function to intersect input extents and round to 
define_extent <- function(he5_path, epsg, mask=NULL, extent=NULL, resolution=30){
  
  if (!("terra" %in% (.packages()))) {
    suppressPackageStartupMessages(library("terra", character.only = TRUE, warn.conflicts = FALSE))
  }
  
  if(!is.character(epsg) || length(epsg) != 1 || !grepl("^epsg:", epsg, ignore.case = TRUE)) {
    stop("Argument 'epsg' must be a string starting with 'epsg:'.")
  }
  epsg_check <- tryCatch({suppressWarnings(terra::crs(epsg)); TRUE}, error = function(e) FALSE)
  if(!epsg_check){
    stop("Argument 'epsg' must be a string starting with 'epsg:' with a valid EPSG value.\n GDAL Error 1: PROJ: proj_create_from_database: crs not found")
  }
  
  # get extent from PRISMA footprint
  prs_footprint <- get_footprint(he5_path = he5_path, product_type = product_type, root_folder = root_folder)
  
  # process user-defined extent
  roi_extent <- NULL
  if(!is.null(extent)){
    
    # check input extent
    roi_char <- unlist(strsplit(extent, split = ","))
    if(length(roi_char) != 4){
      stop("Input extent must be defined with values 'xmin,xmax,ymin,ymax'")
    }
    roi_num <- tryCatch(as.double(roi_char), error=function(e) stop("Extent should be defined with numeric values for 'xmin,xmax,ymin,ymax'"), warning=function(w) stop("Extent should be defined with numeric values for 'xmin,xmax,ymin,ymax'"))
    if(roi_num[1] > roi_num[2] | roi_num[3] > roi_num[4]){
      stop("Input extent must be defined with the following order 'xmin,xmax,ymin,ymax'")
    }
    
    roi_extent <- terra::ext(roi_num)
    # check if coordinates are not provided in Lat/Long
    if(!((roi_num[1] >= -180 && roi_num[2] <= 180) && (roi_num[3] >= -90  && roi_num[4] <= 90))){
      roi_vect <- terra::project(x = terra::as.polygons(roi_extent, crs=terra::crs(epsg)), terra::crs("EPSG:4326"))
    } else {
      roi_vect <- terra::as.polygons(roi_extent, crs=terra::crs("EPSG:4326"))
      roi_extent <- terra::ext(terra::project(x = roi_vect, terra::crs(epsg)))
    }
    # check if user-defined spatial extent intersects image footprint
    roi_int <- suppressWarnings(terra::intersect(prs_footprint, roi_vect))
    if(is.null(roi_int) | length(roi_int) == 0){
      stop("User defined extent does not intersect image footprint.")
    } else {
      # check if image footprint is fully within user-defined spatial extent
      if(!(terra::relate(prs_footprint, roi_vect, "within")[1,1])){
        warning("Image footprint partially falls outside user defined extent.")
      }
    }
    suppressWarnings(rm(list=c("roi_char","roi_num","roi_int")))
  }
  
  # check footprint intersection with vector mask
  mask_out <- NULL
  if(!is.null(mask)){
    # use 'sf'
    # vect_check <- tryCatch({sf::st_read(mask, stringsAsFactors=FALSE, quiet=TRUE); TRUE}, error = function(e) FALSE)
    # if(vect_check){
    #   # import mask vector file
    #   vect_mask <- sf::st_read(mask, stringsAsFactors=FALSE, quiet=TRUE)
    #   vect_mask_epsg <- as.integer(sf::st_crs(vect_mask)$epsg)
    #   # reproject
    #   if(vect_mask_epsg != epsg_num){
    #     vect_mask <- sf::st_transform(vect_mask, crs=sf::st_crs(as.integer(epsg_num)))
    #   }
    # }
    if(!file.exists(mask)){
      stop("Input vector mask file does not exists.")
    }
    
    vect_check <- tryCatch({terra::vect(mask); TRUE}, error = function(e) FALSE)
    if(vect_check){
      # import mask vector file
      vect_mask <- terra::vect(mask)
      vect_mask_epsg <- paste0("epsg:", terra::crs(vect_mask, describe=TRUE)$code)
      if(vect_mask_epsg != "epsg:4326"){
        vect_mask <- terra::project(vect_mask, "epsg:4326")
      }
      # check if user-defined spatial extent intersects image footprint
      mask_int <- suppressWarnings(terra::intersect(prs_footprint, vect_mask))
      if(is.null(mask_int) | length(mask_int) == 0){
        stop("User defined vector mask does not intersect input data.")
      } else {
        if(!(terra::relate(vect_mask, prs_footprint, "within")[1,1])){
          warning("Provided vector mask partially falls outside image footprint.")
        }
        mask_out <- terra::project(mask_int, terra::crs(epsg))
        # get extent from intersection with vector mask
        if(is.null(roi_extent)){
          roi_extent <- terra::ext(mask_out)
        } else {
          mask_int <- suppressWarnings(terra::intersect(roi_vect, mask_int))
          if(is.null(mask_int) | length(mask_int) == 0){
            stop("Provided vector mask does not intersect user defined extent.")
          }
        }
      }
      suppressWarnings(rm(list=c("vect_mask","vect_mask_epsg","mask_int")))
    } else {
      message("Error: Provided vector mask file format not supported.")
      stop("Provided vector mask file format not supported.")
    }
  }
  
  # set extent to match image footprint
  if(is.null(roi_extent)){
    roi_extent <- terra::ext(terra::project(prs_footprint, terra::crs(epsg)))
  }
  
  # round target extent to UTM grid at defined spatial resolution
  roi_extent <- terra::ext(c(floor(as.double(roi_extent[1])/resolution)*resolution, ceiling(as.double(roi_extent[2])/resolution)*resolution, floor(as.double(roi_extent[3])/resolution)*resolution, ceiling(as.double(roi_extent[4])/resolution)*resolution))
  
  # generate raster mask
  if(!is.null(mask_out)){
    mask_out <- terra::rasterize(x = mask_out, y = terra::rast(extent=roi_extent, resolution=resolution, crs=terra::crs(epsg)), field = 1, background = NA, touches = TRUE)
    names(mask_out) <- "mask"
  }
  
  return(list(extent = roi_extent, mask = mask_out))
}

#coregistration_to_s2 ----
coregistration_to_s2_FF <- function(s2_path,
                                 input_file_path,
                                 output_file_path,
                                 target_epsg, 
                                 target_ext, 
                                 dem_path=NULL, 
                                 PRS_band_for_coreg,
                                 prisma_res,
                                 shift_x = 0, 
                                 shift_y = 0
){
  #get all epsg and read input prisma raster image
  s2_read <- terra::rast(s2_path)
  s2_epsg <- paste0("epsg:",terra::crs(s2_read, describe = T)$code)
  prisma_read <- terra::rast(input_file_path)
  prisma_epsg <- paste0("epsg:",terra::crs(prisma_read, describe = T)$code)
  
  # define creation options for output raster file
  wopt <- base::list(filetype="GTiff", progress=FALSE, memfrac=0, gdal=c("COMPRESS=DEFLATE", "PREDICTOR=2", "ZLEVEL=6", "INTERLEAVE=PIXEL", "BIGTIFF=YES", "TILED=YES", "BLOCKXSIZE=128", "BLOCKYSIZE=128", "COPY_SRC_OVERVIEWS=NO", "NUM_THREADS=ALL_CPUS"),
                     #FF
                     # evaluate the need to introducing already a scale factor and offset for the bands (just uncomment the following). 
                     # NB: può essere necessario suppressWarnings() per le funzioni che scrivono i file, per evitare warnings legati al range di valori che va al difuori del datatype (outliers)
                     # datatype="INT2S", offset=0, scale=0.0001, NAflag=-32768,
                     overwrite = TRUE)
  
  # reproject PRISMA image if needed
  if(target_epsg != prisma_epsg){
    #reprojection is needed
    coreg_proj_path <- paste0(dirname(output_file_path),"/",tools::file_path_sans_ext(basename(gsub("*.tif$","_proj.tif",input_file_path))),".tif")
    prisma_projected <- terra::project(x = prisma_read, 
                                       y = target_epsg,
                                       method = "near",
                                       threads = T,
                                       filename = coreg_proj_path,
                                       # wopt = wopt, ES con queste wopt ci vuole una vita a fare la riproiezione. Non essendo il prodotto finale direi che va bene non comprimerlo
                                       overwrite = T)
  }else{
    #reprojection is not needed
    coreg_proj_path <- paste0(dirname(output_file_path),"/",tools::file_path_sans_ext(basename(input_file_path)),".tif")
    prisma_projected <- prisma_read
  }
  
  #shift PRISMA image if needed
  if(shift_x != 0 || shift_y != 0){
    coreg_proj_shift_path = gsub("*.tif$","_shift.tif",coreg_proj_path)
    prisma_shifted <- terra::shift(x = prisma_projected,
                 dx = shift_x, 
                 dy = shift_y)
    terra::writeRaster(x = prisma_shifted,
                       filename = coreg_proj_shift_path)
  }else{
    prisma_shifted <- prisma_projected
    coreg_proj_shift_path <- coreg_proj_path
  }
  
  #reproject s2 image if needed
  if(s2_epsg != target_epsg){
    s2_proj_path <- paste0(dirname(coreg_proj_path),"/",tools::file_path_sans_ext(basename(s2_path)),".tif")
    
    s2_projected <- terra::project(x = s2_read,
                                   y = target_epsg,
                                       method = "near",
                                       threads = T,
                                       filename = s2_proj_path,
                                       # wopt = wopt, ES con queste wopt ci vuole una vita a fare la riproiezione. Non essendo il prodotto finale direi che va bene non comprimerlo
                                       overwrite = T)
  }else{
    s2_proj_path <- paste0(dirname(coreg_proj_path),"/",tools::file_path_sans_ext(basename(s2_path)),".tif")
    
    s2_projected <- terra::writeRaster(x = s2_read,
                                       filename = s2_proj_path,
                                       overwrite = T)
  }
  
  #from now on the variables to be used are
  #s2_proj_path, s2_projected for S2
  #coreg_proj_shift_path, prisma_shifted for PRS
  multiband_image_to_coregister <- coreg_proj_shift_path
  
  #FF the single band used for coregistration is created at the end as a virtual raster, just extracting it from full prisma stack
  # I further used pattern 'singleBand' in place of '52' to make it more generalized (user may have chosen another band)
  single_band_image_to_coregister <- gsub("*.tif$","_singleBand.vrt",multiband_image_to_coregister)
  GDAL_VRT_singleBand_run_command <- base::paste("gdal_translate -q -of VRT", "-b", PRS_band_for_coreg, multiband_image_to_coregister, single_band_image_to_coregister, sep=" ")
  GDAL_VRT_singleBand_log <- suppressWarnings(tryCatch(base::system(GDAL_VRT_singleBand_run_command, ignore.stdout = TRUE, ignore.stderr = TRUE), error=function(e){
    single_band_image_to_coregister <- gsub("*.vrt$","_singleBand.tif",single_band_image_to_coregister)
    raster_read <- terra::rast(multiband_image_to_coregister)[[PRS_band_for_coreg]]
    raster_read <- do.call(terra::writeRaster, c(list(x = raster_read, 
                                                      filename = single_band_image_to_coregister),
                                                 wopt))
  }))
  
  single_band_reference_image <- s2_proj_path
  
  #FF
  # clean workspace
  suppressWarnings(rm(list=c("prisma_read","prisma_projected","s2_projected","prisma_shifted","s2_read")))
  invisible(gc())
  tryCatch(terra::tmpFiles(current = FALSE, orphan = TRUE, remove = TRUE), error = function(e){return(NULL)})
  #FF if the previous is not working, trying the following (be careful!)
  # terra::tmpFiles(current = TRUE, orphan = TRUE, remove = TRUE)
  
  # set arguments
  #FF this arguments have been moved before, to avoid creation of duplicates in the case no shift and no reporjection are required
  arosics_local_path <- base::paste0("python"," ","/config_folder/arosics_local.py")
  
  output_directory <- base::dirname(output_file_path)
  
  # setup AROSICS run command
  arosics_run_command <- base::paste(arosics_local_path, "-v -r", single_band_reference_image, "-t", single_band_image_to_coregister, "-l", base::normalizePath(path=base::paste(output_directory, "/", "AROSICS_coregistration_info.json", sep=""), winslash="/", mustWork=FALSE), "-m", base::normalizePath(path=base::paste(output_directory, "/", "GCP.txt", sep=""), winslash="/", mustWork=FALSE), "-g", base::normalizePath(path=base::paste(output_directory, "/", "points.gpkg", sep=""), winslash="/", mustWork=FALSE), sep=" ")
  
  # run AROSICS to get GCPs
  res <- dockernet_call(dockername = "arosics", 
                        command = arosics_run_command)
  
  invisible(gc())
  
  # import GCPs
  gcp_lines <- base::readLines(con=base::normalizePath(path=base::paste(output_directory, "/", "GCP.txt", sep=""), winslash="/", mustWork=FALSE))
  
  #FF il DEM non ha bisogno di altre operazioni per l'armonizzazione (es. resample) o queste vengono effettuate in passaggi precedenti?
  #project_dem if needed
  if(!is.null(dem_path)){
    dem_projected <- terra::rast(dem_path)
    if(paste0("epsg:",terra::crs(dem_file, describe = T)$code) != target_epsg){
      dem_in_path <- dem_path
      dem_path <- gsub(".tif","_reprojected.tif",dem_path)
      dem_projected <- terra::project(x = dem_projected, 
                                      y = target_epsg, 
                                      method = "bilinear", #FF suggerisco l'utilizzo di questo metodo di resampling per il DEM
                                      threads = TRUE,
                                      filename = dem_path,
                                      filetype="GTiff", 
                                      progress=FALSE, 
                                      memfrac=0,
                                      gdal=c("COMPRESS=LZW", "TILED=YES", "BLOCKXSIZE=128", "BLOCKYSIZE=128", "NUM_THREADS=ALL_CPUS"),
                                      overwrite = TRUE
      )
      file.remove(dem_in_path) #FF perchè va rimosso il dem in input? era già un file temporaneo?
    }
    
    # library(tidytable)
    gcp_x_y <- read.table(text = as.character(gcp_lines), header = FALSE) |>
      dplyr::rename(easting = V3, northing = V4) |>
      dplyr::rename(X_map = V1, Y_map = V2) |>
      tidytable::mutate(ID = row_number()) |>
      data.table::as.data.table() |>
      terra::vect(geom = c("easting", "northing"), crs = target_epsg, keepgeom = T)
    
    get_altitudes <- terra::extract(x = dem_projected, y = gcp_x_y, ID = T)
    names(get_altitudes) <- c("ID","z")
    gcp <- get_altitudes |> tidytable::left_join(gcp_x_y |> data.table::as.data.table(), by = "ID") |>
      tidytable::select(-ID) |>
      tidytable::select(X_map, Y_map, easting, northing, z) |>
      data.table::as.data.table()
    write.table(gcp,base::paste(output_directory, "/", "GCP.txt", sep=""), append = F, row.names = F, col.names = F)
    list_gcp <- lapply( 1:nrow(gcp), function(n) {paste(as.character(gcp[n,]), collapse = " ")} )
    gcp_args <- base::paste(base::paste("-gcp", list_gcp, sep=" "), collapse=" ")
  }else{
    gcp_args <- base::paste(base::paste("-gcp", gcp_lines, sep=" "), collapse=" ")
  }
  
  #orthorectification function using second-order RPF with GCPs 
  if(!is.null(dem_path)){
    gcp_prova <- gcp |> tidytable::rename(j = X_map, i = Y_map, x = easting, y = northing) |> #HERE I revert (X,Y) to (i,j) since PRISMA is taking in descending orbit #LET USER CHOOSE
      tidytable::mutate(x2 = x^2, y2 = y^2, z2 = z^2, xy = x*y, yz = y*z, xz = x*z)
    
    linear_model_i <- lm(i ~ x + y + z + xy + xz + yz + x2 + y2 + z2 + I(i*x) + I(i*y) + I(i*z) + I(i*xy) + I(i*xz) + I(i*yz) +
                           I(i*x2) + I(i*y2) + I(i*z2), data = gcp_prova)
    
    linear_model_j <- lm(j ~ x + y + z + xy + xz + yz + x2 + y2 + z2 + I(j*x) + I(j*y) + I(j*z) + I(j*xy) + I(j*xz) + I(j*yz) +
                           I(j*x2) + I(j*y2) + I(j*z2), data = gcp_prova)
    
    #####
    #####get orthoprojection of PRISMA into S2 grid
    #####
    s2_raster <- terra::rast(s2_path)
    # library(tidytable)
    s2_df <- as.data.frame(s2_raster, xy =T)[,c(1,2)] |> tidytable::mutate(flag = row_number() %% 9) |>
      tidytable::filter(flag == 0) |> tidytable::select(-flag) |> as.data.frame() 
    rm(s2_raster)
    invisible(gc())
    terra::gdalCache(10000000000000)
    terra::terraOptions(memmax = 24, memfrac = 0.9)
    s2_grid_df_ext <- terra::extract(dem_projected, s2_df, xy = T) |> tidytable::select(-ID) 
    colnames <- colnames(s2_grid_df_ext)[colnames(s2_grid_df_ext) != "x" & colnames(s2_grid_df_ext) != "y"]
    s2_grid_df <- s2_grid_df_ext |> tidytable::rename(z = all_of(colnames))
    rm(s2_grid_df_ext)
    rm(s2_df)
    invisible(gc())
    s2_grid <- s2_grid_df |> tidytable::mutate(i = predicted(linear_model_i,x,y,z), j = predicted(linear_model_j,x,y,z))
    rm(s2_grid_df)
    invisible(gc())
    
    #filter the s2_grid by extent in the PRISMA image back
    #then sample the PRISMA image back using nearest neighbor
    PRISMA_grid_x_range <- nrow(prisma_projected)
    PRISMA_grid_y_range <- ncol(prisma_projected)
    s2_grid_filtered <- s2_grid |> 
      tidytable::mutate(i = round(i), j = round(j)) |>
      tidytable::filter(i > 0 & j > 0 & i < PRISMA_grid_x_range & j < PRISMA_grid_y_range) |>
      tidytable::group_by(i,j) |>
      tidytable::mutate(z_mean = mean(z), x_mean = mean(x), y_mean = mean(y)) |>
      tidytable::ungroup() |>
      tidytable::select(-x,-y,-z) |>
      tidytable::rename(z = z_mean, x = x_mean, y = y_mean) |>
      unique()
    rm(s2_grid)
    invisible(gc())
    
    
    saveRDS(s2_grid_filtered, paste0(base::dirname(output_file_path),"/s2_grid_filtered.rds"))
    #as.numeric(prisma_projected[raster::cellFromRowCol(prisma_projected, c(800,700,600), c(800,700,600))])
    #s2_grid_filtered$value <- as.numeric(prisma_projected[raster::cellFromRowCol(prisma_projected, s2_grid_filtered$i, s2_grid_filtered$j)])
    #s2_prova <- s2_grid_filtered |> filter(i > 800 & i < 820 & j > 800 & j < 820)
    
    #nome_colonna <- paste(colnames(s2_grid_sampled |> select(-x,-y)),"_mean", sep = "")
    #nome_vecchio_colonna <- colnames(s2_grid_sampled |> select(-x,-y))
    
    #s2_grid_filtered <- s2_grid_filtered |> filter(i > 600 & i < 900 & j > 600 & j < 900)
    ###############
    s2_grid_spectra <- prisma_projected[raster::cellFromRowCol(prisma_projected, s2_grid_filtered$i, s2_grid_filtered$j)]
    saveRDS(s2_grid_spectra,paste0(base::dirname(output_file_path),"/s2_grid_spectra.rds"))
    invisible(gc())
    s2_grid_sampled <- cbind(s2_grid_filtered$i,s2_grid_filtered$j,s2_grid_spectra) |>
      tidytable::rename(i = any_of(c("s2_grid_filtered$i")), j = any_of(c("s2_grid_filtered$j"))) |>
      tidytable::right_join(s2_grid_filtered) |>
      tidytable::select(-i,-j,-z)
    saveRDS(s2_grid_sampled,paste0(base::dirname(output_file_path),"/s2_grid_sampled.rds"))
    rm(s2_grid_spectra)
    rm(s2_grid_filtered)
    invisible(gc())
    #library(tidytable)
    s2_grid_sampled <- readRDS(paste0(base::dirname(output_file_path),"/s2_grid_sampled.rds"))
    s2_grid_sampled_dt <- s2_grid_sampled |> data.table::as.data.table() 
    rm(s2_grid_sampled)
    invisible(gc())
    
    #with all pixels
    #empty_raster <- terra::rast(crs = target_epsg, extent = terra::ext(min(s2_grid_sampled_dt$x),max(s2_grid_sampled_dt$x),min(s2_grid_sampled_dt$y),max(s2_grid_sampled_dt$y)),
    #                            resolution = c(30,30), nlyrs = 230)
    
    #with x y distribution
    quantile <- 0.01
    nlyrs <- terra::nlyr(prisma_projected)
    empty_raster <- terra::rast(crs = target_epsg, extent = terra::ext(quantile(s2_grid_sampled_dt$x,quantile),quantile(s2_grid_sampled_dt$x,1-quantile),quantile(s2_grid_sampled_dt$y,quantile),quantile(s2_grid_sampled_dt$y,1-quantile)),
                                resolution = terra::res(prisma_projected), nlyrs = nlyrs)
    
    #empty_raster <- terra::rast(crs = target_epsg, extent = terra::ext(640000,645000,5170000,5180000),
    #                            resolution = c(30,30), nlyrs = 230)
    s2_grid_sampled_vect <- terra::vect(s2_grid_sampled_dt, crs = target_epsg, geom = c("x","y"))
    
    names <- colnames(s2_grid_sampled_dt)[colnames(s2_grid_sampled_dt) != "x" & colnames(s2_grid_sampled_dt) != "y"]#UPDATE: use not column position but names
    rm(s2_grid_sampled_dt)
    invisible(gc())
    output_raster <- terra::rasterize(s2_grid_sampled_vect, empty_raster, field = names)
    rm(s2_grid_sampled_vect)
    rm(empty_raster)
    invisible(gc())
    #terra::writeRaster(output_raster, paste0(base::dirname(output_file_path),"/raster_not_focal.tif"), overwrite = T)
    
    #fill NA with bilinear value
    output_focal <- terra::focal(output_raster, w=3, fun=mean, na.policy="only", na.rm=T) #FIX: use focal only if it finds at least two values 
    output_focal_again <- terra::focal(output_focal, w=3, fun=mean, na.policy="only", na.rm=T)
    rm(output_focal)
    invisible(gc())
    # output_file <- base::paste0(output_directory,"/",gsub(".tif","_ortho.tif",basename(input_file_path)))
    # 
    # out_file <- set_wvl_time(output_file_path = output_file,
    #                        output_file = output_focal_again,
    #                        wvl = all_wvl)
    # 
    terra::writeRaster(x = output_focal_again,
                       filename = output_file_path,
                       # wopt = base::list(gdal = c("COMPRESS=LZW", "TILED=YES")),
                       overwrite = T
    )
    
    rm(output_focal_again)
    invisible(gc())
    
    #s2_grid_x_range <- nrow(s2_raster)
    #s2_grid_y_range <- ncol(s2_raster)
    #s2_grid_number_of_cells <- s2_grid_x_range*s2_grid_y_range
    #s2_grid_list_of_cells <- lapply(1:s2_grid_number_of_cells, function(pixel){raster::xyFromCell(s2_raster,pixel)})
    
    #raster::xyFromCell(dem_projected, raster::cellFromRowCol(dem_projected, 800, 800))
    #file.remove(paste0(base::dirname(output_file_path),"/raster_not_focal.tif"))
  }else{
    # create VRT with GCP
    GDAL_VRT_run_command <- base::paste("gdal_translate -q -of VRT", gcp_args, multiband_image_to_coregister, base::normalizePath(path=base::paste(output_directory, "/", "multiband_file_with_GCP.vrt", sep=""), winslash="/", mustWork=FALSE), sep=" ")
    writeLines(GDAL_VRT_run_command, base::paste(output_directory, "/", "GDAL_VRT_run_command.sh", sep=""))
    cmd_gdal_translate <- paste0("sh ", base::paste(output_directory, "/", "GDAL_VRT_run_command.sh", sep=""))
    
    res <- dockernet_call(dockername = "arosics", 
                          command = cmd_gdal_translate)
    
    # warp input image using second order polynomial
    GDAL_WARP_run_command <- base::paste("gdalwarp -q -of GTiff -r near -order 2 -tap -tr",prisma_res,prisma_res,"-t_srs", target_epsg, "-te", target_ext, base::normalizePath(path=base::paste(output_directory, "/", "multiband_file_with_GCP.vrt", sep=""), winslash="/", mustWork=TRUE), output_file_path, sep=" ")
    
    res <- dockernet_call(dockername = "arosics", 
                          command = GDAL_WARP_run_command)
  }
  
  
  invisible(gc())
  
  #convert DEM from geoid to ellipsoidal
  #gdalwarp -s_srs "+proj=longlat +datum=WGS84 +no_defs +geoidgrids=/space/put_PRISMA_he5_and_S2_tif_here/DEM/egm96_15.gtx" -t_srs "+proj=longlat +datum=WGS84 +no_def" /space/put_PRISMA_he5_and_S2_tif_here/DEM/Senales_2024_02.tif /space/put_PRISMA_he5_and_S2_tif_here/DEM/Senales_2024_02_ellipsoid.tif
  lapply(list(coreg_proj_path, coreg_proj_shift_path, s2_proj_path, single_band_image_to_coregister, base::normalizePath(path=base::paste(output_directory, "/", "multiband_file_with_GCP.vrt", sep=""), winslash="/", mustWork=FALSE)),
         function(x){
           suppressWarnings(tryCatch(file.remove(x)))
         })
}

#_____________________________________________________________________
#regrid ----
#_____________________________________________________________________
regrid_function <- function(master_image_path, 
                            input_file_path,
                            output_file_path,
                            resample_type){
  
  master <- terra::rast(master_image_path)
  slave <- terra::rast(input_file_path)
  
  if(terra::crs(master, describe = T)$code != terra::crs(slave, describe = T)$code){
    reproject <- terra::project(slave, y = paste0("EPSG:",terra::crs(master, describe = T)$code))
    slave <- reproject
  }
  
  terra::extend(x = master,
                y = slave,
                fill = 0,
                filename = base::paste0(base::dirname(output_file_path),"/PRISMA_extend.tif"),
                overwrite = T)
  
  terra::resample(x = slave,
                  y = terra::rast(base::paste0(base::dirname(output_file_path),"/PRISMA_extend.tif")),
                  method = resample_type,
                  threads = T,
                  by_util = T,
                  filename = output_file_path,
                  # wopt = base::list(gdal = c("COMPRESS=LZW", "TILED=YES")),
                  overwrite = T)
  
  file.remove(base::paste0(base::dirname(output_file_path),"/PRISMA_extend.tif"))
  
}

#_____________________________________________________________________
#crop ----
#_____________________________________________________________________
crop_function <- function(master_image_path, 
                          input_file_path, 
                          output_file_path){
  
  master <- terra::rast(master_image_path)
  slave <- terra::rast(input_file_path)
  
  if(terra::crs(master, describe = T)$code != terra::crs(slave, describe = T)$code){
    reproject <- terra::project(slave, y = paste0("EPSG:",terra::crs(master, describe = T)$code))
    slave <- reproject
  }
  
  slave_resample <- terra::resample(slave, master, method = "near") #this is needed when not using regrid before
  slave_crop <- terra::crop(slave_resample, master) #this crop the maximum extent of slave to the maximum extent of master so 
  #the slave_crop will be in the rectangle around the master
  slave_mask <- terra::mask(slave_crop, master[[1]]) #this will put to NA all the pixels that in the rectangle around master have no value in master
  #thus keeping only the master footprint
  
  terra::writeRaster(x = slave_mask,
                     filename = output_file_path,
                     # wopt = base::list(gdal = c("COMPRESS=LZW", "TILED=YES")),
                     overwrite = T)
}

#_____________________________________________________________________
#smooth ----
#_____________________________________________________________________
smooth_spectra <- function(input_file_path,
                           PRISMA_config,
                           #PRISMA_bad_bands_table = bad_bands_vector,
                           PRISMA_wvl_info,
                           output_file_path,
                           full_230_bands,
                           n_threads = 1
){
  #prev version: input_wvl <- PRISMA_config$center
  input_wvl <- PRISMA_wvl_info$wl
  
  bad_bands_vector <- c(
    837, 872,
    922, 962,
    1098, 1122,
    1150, 1155,
    1184, 1209,
    1249, 1286,
    1338, 1471,
    1792, 1960
  )
  
  #findInterval() produce a vector containing the interval number in which the value falls.The numbers produced by findInterval start with 0 if the value is smaller than the minimum of the first interval, hence if the interval number is uneven, the bands falls in a bad bands range. The X %% 2) != 0 finds all uneven values.
  input_bad_bands <- which((findInterval(input_wvl, bad_bands_vector) %% 2) != 0) 
  
  selection_vector <- 1
  
  if(full_230_bands){
    selection_vector <- c(0,1)
  }
  
  #which output bands
  output_wvl <- PRISMA_config |>
    tidytable::filter(BND_SEL %in% selection_vector) |>
    tidytable::pull(center)
  
  #print("Define spline function")
  
  
  
  #print("Read terra image")
  
  terra_image <- terra::rast(input_file_path)
  
  #print("Apply smoothing")
  
  #terra::terraOptions(memmin = 30, print=T, progress = 1, memfrac = 0.8, verbose = T)
  
  #terra::gdalCache(1000000)
  # bb <- c()
  # for(i in 1:(terra::nrow(terra_image_sub)*terra::ncol(terra_image_sub))){
  #   df <- as.data.frame(terra_image_sub[i]) |> pivot_longer(names_to = "band", values_to = "value")
  #   df_na <- df |> filter(is.na(value))
  #   bb <- c(bb,df_na$band)
  #   bb <- unique(bb)  
  # }
  
  smoothed_file <- terra::app(
    x = terra_image,
    fun = spline_fun,
    band_center_input = input_wvl, 
    bad_bands_pos = input_bad_bands, 
    band_center_output = output_wvl,
    df=40,
    
    cores = n_threads
  )
  
  terra::writeRaster(x = smoothed_file,
                     filename = output_file_path,
                     # wopt = base::list(gdal = c("COMPRESS=LZW", "TILED=YES")),
                     overwrite = T)
}

spline_fun <- function(pixel, band_center_input, bad_bands_pos, band_center_output, df = 40) {
  # togliamo le bande cattive
  ref_valid <- pixel[-bad_bands_pos]
  wvl_valid <- band_center_input[-bad_bands_pos]
  
  if (base::any(is.na(ref_valid))) {
    return(base::rep(NA_real_, base::length(band_center_output)))
  }
  
  sp <- stats::smooth.spline(x = wvl_valid, y = ref_valid, df = df)
  y_smooth <- stats::predict(sp, x = band_center_output)$y
  # limitiamo a zero
  y_smooth[y_smooth < 0] <- 0
  return(y_smooth)
}

#_____________________________________________________________________
#add_PRISMA_metadata ----
#_____________________________________________________________________
add_PRISMA_metadata <- function(output_file_path,
                                PRISMA_config, #here I get the wavelength of the smoothed
                                PRISMA_angle_info, #here I get the time
                                PRISMA_wvl_info, #here I get the wavelength of the not smoothed
                                full_230_bands
                                ){
  
  processing <- tools::file_path_sans_ext(strsplit(basename(output_file_path),"_")[[1]][[length(strsplit(basename(output_file_path),"_")[[1]])]])
  
  if(grepl(pattern = "S", x = processing)){
    
    selection_vector <- 1
    
    if(full_230_bands){
      selection_vector <- c(0,1)
    }
    
    smoothed_config <- PRISMA_config |>
      tidytable::filter(BND_SEL %in% selection_vector) 
    
      band_wavelengths <- smoothed_config$center
      # band_names <- paste0("B",sprintf("%03d",as.integer(gsub("B","",smoothed_config$Name))))
      band_names <- smoothed_config$Name
      band_fwhms <- smoothed_config$fwhm
  }else{
    # band_names <- paste0("B",sprintf("%03d",PRISMA_wvl_info$band))
    band_names <- paste0("B",PRISMA_wvl_info$band)
    band_wavelengths <- PRISMA_wvl_info$wl
    band_fwhms <- PRISMA_wvl_info$fwhm
  }
  
  #read raster
  input_file <- terra::rast(output_file_path)
  
  #write time
  datetime <- as.POSIXlt(as.POSIXct(gsub("T", " ",PRISMA_angle_info$date)))
  terra::time(input_file) <- rep(x = datetime, times = terra::nlyr(input_file))
  
  #print raster
  output_file_path_envi <- gsub("\\.tif$",".envi",output_file_path)
  terra::writeRaster(x = input_file,
                     filename = output_file_path_envi,
                     # wopt = base::list(gdal = c("COMPRESS=LZW", "TILED=YES")),
                     overwrite = T)
  
  #write band names, wavelengths and fwhms
  hdr_file_path <- gsub("\\.envi$",".hdr",output_file_path_envi)
  
  old_header <- read_ENVI_header(header_path = hdr_file_path)
  
  old_header <- old_header[!grepl(pattern = "band names",
                                 x = old_header)]
  
  old_header <- old_header[!grepl(pattern = "wavelength",
                                  x = old_header)]
  
  old_header <- old_header[!grepl(pattern = "fwhm",
                                  x = old_header)]
  
  old_header <- old_header[!grepl(x = old_header,
                                  pattern = "bbl")]
  
  file.remove(hdr_file_path)
  
  writeLines(text = old_header,
             con = hdr_file_path)
  
  cat(paste0("band names = {",paste0(band_names, collapse = ", "), "}"),
      file = hdr_file_path,
      append = T)
  
  cat("\n", paste0("wavelength = {",paste0(band_wavelengths, collapse = ", "), "}"),
      file = hdr_file_path,
      append = T)
  
  cat("\n", paste0("wavelength units = Nanometers"),
      file = hdr_file_path,
      append = T)
  
  cat("\n", paste0("fwhm = {",paste0(band_fwhms, collapse = ", "), "}"),
      file = hdr_file_path,
      append = T)
  
  #remove the xml file
  file.remove(list.files(dirname(output_file_path),
                         pattern = "*.xml$",
                         full.names = T))
  
  aaa = terra::rast(output_file_path_envi)
  
  terra::writeRaster(aaa,
                     output_file_path,
                     overwrite =T)
  
  
  file.remove(list.files(dirname(output_file_path),
                         pattern = "*.envi$",
                         full.names = T))
  
  # file.remove(gsub("*.tif$",".hdr",output_file_path))
  
  # file.remove(list.files(dirname(output_file_path),
  #                        pattern = "*.aux.json$",
  #                        full.names = T))
}

#_____________________________________________________________________
#naming_convention ----
#_____________________________________________________________________
naming_convention <- function(out_folder,
                              input_file_path, 
                              name_of_current_output_folder, 
                              current_operation, 
                              index_of_chained_operations, 
                              PRISMA_angle_info,
                              product_type){
  
  if(current_operation == "smooth"){
    #spectral smoothing 
    letter_to_add <- "S"
  }
  if(current_operation == "coreg"){
    #coregistration to the S2
    letter_to_add <- "C"
  }
  if(current_operation == "regrid"){
    #regridding around the master image
    letter_to_add <- "R"
  }
  if(current_operation == "ortho"){
    #orthoprojection
    letter_to_add <- "O"
  }
  if(current_operation == "crop"){
    #trimming of the raster around the master image
    letter_to_add <- "T"
  }
  if(current_operation == "addmetadata"){
    #add metadata to the printed file
    letter_to_add <- "M"
  }
  if(current_operation == "isofit"){
    #atmospheric correction
    letter_to_add <- "A"
  }
  
  #STILL TO BE DISCUSSED https://github.com/emanuelespiritowork/PRISTAR-GEOSPEC/issues/31
  if(current_operation == "inject"){
    #inject L0 into L1
    letter_to_add <- "I"
  }
  
  if(index_of_chained_operations > 1){
    old_basename <- basename(input_file_path)
    new_basename <- gsub("*.tif$", paste0(letter_to_add,".tif"),old_basename)
    output_file_path <- paste0(name_of_current_output_folder,"/",new_basename)
  }else{
    date <- as.Date(as.POSIXct(gsub("T", " ",PRISMA_angle_info$date)))
    time <- hms::as_hms(as.POSIXct(gsub("T", " ",PRISMA_angle_info$date)))
    time_string <- paste0(sprintf("%02d", as.POSIXlt(time)$hour),sprintf("%02d", as.POSIXlt(time)$min),sprintf("%02d", base::round(as.POSIXlt(time)$sec,0)))
    date_string <- gsub("-","",date)
    datetime <- paste0(date_string,"t",time_string) 
    
    new_basename <- paste(c("PRS",product_type,datetime,letter_to_add), collapse = "_")
    output_file_path <- paste0(name_of_current_output_folder,"/",new_basename,".tif")
    
  }
  
  return(output_file_path)
}

#get_starting_prisma_image ----
get_starting_prisma_image <- function(unchained_out_folder){
  input_file_path <- base::list.files(path = unchained_out_folder, pattern = "\\FULL.tif$", full.names = T, recursive = F)
  
  if(identical(input_file_path,character(0))){
    stop("No readable PRISMA image found at", unchained_out_folder)
  }
  
  return(input_file_path)
}

#dockernet_call ----
dockernet_call <- function(dockername, #arosics or isofit 
                           command){
  request <- httr2::request(paste0("http://",dockername,":8000/run")) |>
    httr2::req_body_json(list(command = command)) |>
    httr2::req_options(
      timeout_ms = 333333000,       
      low_speed_limit = 0,    #Set to 0 to disable
      low_speed_time  = 3600  #seconds
    ) |>
    httr2::req_perform()
  
  res <- request |>
    httr2::resp_body_json()
  
  return(res)
}

#create_thumbnail ----
create_thumbnail <- function(input_file_path,
                             out_folder){
  read_raster <- terra::rast(input_file_path, lyrs = c(10,20,31,52,124))
  filename_rgb <- paste0(dirname(out_folder), "/", gsub("*.tif$","_rgb.png",basename(input_file_path)))
  filename_false <- paste0(dirname(out_folder), "/", gsub("*.tif$","_false.png",basename(input_file_path)))
  filename_swir <- paste0(dirname(out_folder), "/", gsub("*.tif$","_swir.png",basename(input_file_path)))
  png(filename = filename_rgb)
  terra::plotRGB(x = read_raster,
                 r = 3, g = 2, b = 1, stretch = "hist")
  dev.off()
  png(filename = filename_false)
  terra::plotRGB(x = read_raster,
                 r = 4, g = 3, b = 2, stretch = "hist")
  dev.off()
  png(filename = filename_swir)
  terra::plotRGB(x = read_raster,
                 r = 5, g = 4, b = 3, stretch = "hist")
  dev.off()
  return(0)
}

#read_ENVI_header ----
read_ENVI_header <- function(header_path){
  header_read <- invisible(readLines(header_path))
  
  with_both_parenthesis <- header_read[grepl("\\{.*\\}",as.list(header_read))] #ACCEPTED here we find all the lines that contains both { and }
  vector <- 1:length(as.list(header_read))
  start <- vector[grepl("\\{",as.list(header_read)) & !grepl("\\}",as.list(header_read))] #NOT ACCEPTED start
  end <- vector[grepl("\\}",as.list(header_read)) & !grepl("\\{",as.list(header_read))] #NOT ACCEPTED end
  from_start_to_end <- c()
  for(i in 1:length(start)){
    from_start_to_end[i] <- paste0(header_read[start[i]:end[i]], collapse = "") 
  }
  elaborated_indices <- sort(unique(c(c(rbind(start,end)),
                                      which((findInterval(x = vector, vec = c(rbind(start,end))) %% 2) != 0),
                                      which(grepl("\\{.*\\}",as.list(header_read))))))
  not_elaborated <- header_read[! vector %in% elaborated_indices]
  
  all_header_parameters <- c(not_elaborated,
                             from_start_to_end,
                             with_both_parenthesis)
  
  return(all_header_parameters)
}

#get_input_cloud_path ----
get_input_cloud_path <- function(cloud_present_in_stack,
                                 input_file_path){
  if(cloud_present_in_stack){
    return(list.files(path = dirname(input_file_path), pattern = "cloudmask", full.names = T))
  }else{
    return(NULL)
  }
}

#get_output_cloud_path ----
get_output_cloud_path <- function(cloud_present_in_stack,
                                  output_file_path){
  if(cloud_present_in_stack){
    return(gsub("*.tif$", "_cloudmask.tif", output_file_path))
  }else{
    return(NULL)
  }
}

#check_folder_structure ----
check_folder_structure <- function(path){
  #check folder structure for coregistration
  
  list_of_folders <- dir(path= path, full.names = T)
  
  list_of_he5 <- lapply(list_of_folders, function(x){list.files(path = x, full.names = T, pattern = "*.he5$")})
  
  list_of_s2 <- lapply(list_of_folders, function(x){list.files(path = x, full.names = T, pattern = glob2rx("S2*.tif$"), ignore.case = T)})
  
  number_of_files_per_folder <- lapply(list_of_folders, function(x){length(list.files(include.dirs = T, path = x, full.names = T, recursive = F))})
  
  check_list_of_s2 <- unlist(lapply(list_of_s2, function(x){identical(x,character(0))}))
  
  check_list_of_he5 <- unlist(lapply(list_of_he5, function(x){identical(x,character(0))}))
  
  if(sum(check_list_of_s2) == 0 & sum(check_list_of_he5) == 0 & sum(number_of_files_per_folder != 2) == 0){
    return(TRUE)
  }else{
    return(FALSE)
  }
  
}

#clean_folder_structure ----
clean_folder_structure <- function(path){
  list_of_folders <- dir(path= path, full.names = T)
  
  list_of_he5 <- unlist(lapply(list_of_folders, function(x){list.files(path = x, full.names = T, pattern = "*.he5$")}))
  
  list_of_s2 <- unlist(lapply(list_of_folders, function(x){list.files(path = x, full.names = T, pattern = glob2rx("S2*.tif$"), ignore.case = T)}))
  
  list_of_all_files <- unlist(lapply(list_of_folders, function(x){list.files(path = x, full.names = T, include.dirs = T, recursive = F)}))
  
  list_of_needed_files <- c(list_of_he5,list_of_s2)
  
  list_of_not_needed <- list_of_all_files[! list_of_all_files %in% list_of_needed_files]
  
  check_list_of_not_needed <- length(lapply(list_of_not_needed, function(x){identical(x,character(0))}))
  
  list_of_not_needed_files <- list_of_not_needed[file.exists(list_of_not_needed) & !dir.exists(list_of_not_needed)]
  
  list_of_not_needed_dirs <- list_of_not_needed[!(file.exists(list_of_not_needed) & !dir.exists(list_of_not_needed))]
  
  if(check_list_of_not_needed != 0){
    file.remove(list_of_not_needed_files)
    
    unlink(list_of_not_needed_dirs, recursive = T)
  }
  
  if(check_folder_structure(path)){
    print("Cleaned")
    return(TRUE)
  }else{
    print("Something went wrong")
    return(FALSE)
  }
}
