# ============================================================
#setup
# ============================================================
setwd('b3/example_cakile')
library(dplyr)
library(rnaturalearth)
library(sf)
library(ggplot2)

#run the filter missing coords function from the cubit utils
filter_missing_coords <- function(data, y_col = "decimalLatitude", x_col = "decimalLongitude") {
  # changed to user-defined columns of coordinates
  data_filt <- data[complete.cases(data[, c(y_col, x_col)]), ]
  #complete cases doesn't recognize certain cases in which there is nothing in these columns
  data_filt <- data_filt[which(data_filt[y_col]!="" | data_filt[x_col]!="" ),]
  
  return(data_filt)
}

# ============================================================
#create black sea area map
# ============================================================

#get map from rnaturalearth

#cropped worldmap works better than europe
world <- ne_countries(
  scale = "medium",
  returnclass = "sf"
) 

#transform to equal earth projection
world_eqearth <- st_transform(world, crs = 8857)



# Create geographic bounding box to transform the limits
bbox_geo <- st_as_sfc(st_bbox(c(xmin=27, xmax=48, ymin=40, ymax=48), crs=4326))

# Project to Equal Earth
bbox_ee <- st_transform(bbox_geo, ee)

#take the limits from this
limits_bbox <- st_bbox(bbox_ee)
proj_xlim <- c(limits_bbox['xmin'], limits_bbox['xmax'])
proj_ylim <- c(limits_bbox['ymin'], limits_bbox['ymax'])

# ============================================================
#read and transform the data
# ============================================================

lit_cakile_dataset <- read.csv('cakileMaritima_materialCitation_BlackSeadataset(Ca_mar_eux_dataset_BlackSea).csv', 
                           sep=';', fileEncoding = "latin1")

gbif_cakile_data <- read.csv('0008460-261023074918325_gbif_csv_polygon_range/0008460-261023074918325_gbif_polygon.csv', sep='\t')


#transform the data
pts_lit_cakile <- st_as_sf(lit_cakile_dataset, coords = c("decimalLongitude", "decimalLatitude"), crs = 4326)
pts_lit_cakile_ee <- st_transform(pts_lit_cakile, "ESRI:54035")
pts_lit_cakile_ee <- filter(pts_lit_cakile_ee, year <= 2021)
coords_lit_cakile_ee <- st_coordinates(pts_lit_cakile_ee)

#filter missing coords in gbif data
gbif_data_filt <- filter_missing_coords(gbif_cakile_data)

#do the same for gbif data
pts_gbif <- st_as_sf(gbif_data_filt, coords = c("decimalLongitude", "decimalLatitude"), crs = 4326)
pts_gbif_ee <- st_transform(pts_gbif, "ESRI:54035")
pts_gbif_ee <- filter(pts_gbif_ee, year <= 2021) 
coords_gbif_ee <- st_coordinates(pts_gbif_ee)

# ============================================================
#plot the data
# ============================================================

ggplot() +
  
  geom_sf(data = world_eqearth, fill = "grey90",
          color = "grey50",
          linewidth = 0.3)  +
  theme_minimal() +
  labs(title = "Europe Map with rnaturalearth") + 
  geom_point(data = coords_lit_cakile_ee, mapping = aes(x = X, y = Y), colour = "red") +
  coord_sf(xlim = proj_xlim, ylim = proj_ylim) +
  
  # Water
  theme(panel.background = element_rect(fill = "lightblue",  linetype = 0) )

#for 2021
ggplot() +
  
  geom_sf(data = world_eqearth, fill = "grey90",
          color = "grey50",
          linewidth = 0.3)  +
  theme_minimal() +
  labs(title = "Europe Map with rnaturalearth") + 
  geom_point(data = coords_lit_cakile_ee, mapping = aes(x = X, y = Y), colour = "red") +
  geom_point(data = coords_gbif_ee, mapping = aes(x = X, y = Y), colour = "blue") +
  coord_sf(xlim = proj_xlim, ylim = proj_ylim) +
  
  # Water
  theme(panel.background = element_rect(fill = "lightblue",  linetype = 0) )


# ============================================================
#assess the temporal and spatial coverage of both cubes 
# ============================================================

# installation requires the "remotes" package
# install.package("remotes")

#remotes::install_github("inbo/effectclass")
#install.packages("dubicube", repos = c("https://b-cubed-eu.r-universe.dev", "https://cloud.r-project.org"))
#install.packages("b3gbi", repos = c("https://b-cubed-eu.r-universe.dev", "https://cloud.r-project.org"))
library(dubicube)
library(b3gbi)
start_year <- 2000
end_year <- 2021


cube_cakile <- read.csv('cakileMaritima_materialCitation_cube.csv')
cube_cakile$speciesKey <- 69737
cube_cakile_processed <- process_cube(cube_cakile, cols_occurrences = 'count', 
                                      first_year = start_year, last_year=end_year)
diagnose_cube(cube_cakile_processed)


gbif_cube_polygon_cubit <- read.csv('0008460-261023074918325_gbif_csv_polygon_range/gbif_cube_polygon_madewithcubit.csv', sep=',')
gbif_cubit_processed <- process_cube(gbif_cube_polygon_cubit, cols_occurrences='count',
                                     first_year = start_year, last_year=end_year)
diagnose_cube(gbif_cubit_processed)


sort(unique(gbif_cube_polygon_cubit$year)) #missing 2002


###merged cube

merged_cube_final <- read.csv('merged_materialCitation_gbif_cube.csv')
merged_cube_final$speciesKey <- 69737
merged_cube_processed <- process_cube(merged_cube_final, cols_occurrences='count',
                                      first_year = start_year, last_year=end_year)
diagnose_cube(merged_cube_processed)

cellcodes_shared <- filter(merged_cube_final, 
                           CellCode %in% gbif_cube_polygon_cubit$CellCode & CellCode %in% cube_cakile$CellCode)


cellcode_n_table_merged <- cellcodes_shared |> group_by(CellCode) |> tally()

cellcode_n_table_gbif <- gbif_cube_polygon_cubit |> filter(CellCode %in% cellcodes_shared$CellCode) |>
  group_by(CellCode) |> tally()

merged_n_tables <- full_join(cellcode_n_table_merged, cellcode_n_table_gbif, by='CellCode')
names(merged_n_tables) <- c('CellCode', 'Merged_dataset', 'GBIF_dataset')

#in how many grid cells from gbif dataset the number of years covered increased
merged_n_tables |> filter(GBIF_dataset < Merged_dataset) |> tally()










