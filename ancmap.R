# Create an animation of known and simulated ancestor birthplace locations
# By Alec van Helsdingen
# 11 January 2026

# Libraries
library(leaflet)
library(stats)
library(sf)
library(spData)
library(sp)
library(ggplot2)
library(gganimate)

# FUNCTIONS:

# Determines whether a point on the Earth lies within a given rectangle
within_rectangle=function(lat, long, latmin, latmax, longmin, longmax){
  if (lat < latmin){
    return(FALSE)
  }
  if (lat > latmax){
    return(FALSE)
  }
  if (long < longmin){
    return(FALSE)
  }
  if (long > longmax){
    return(FALSE)
  }
  return(TRUE) # Only if all 4 tests passed
}

# Returns boolean indicating whether a point is on land
# The function is not perfect around coastlines due to approximate data
is_land=function(lat,long) {
  # Discard invalid coordinates and polar regions
  # Discard points in the Americas, sub-Saharan Africa or Oceania
  if((lat > 68) || (lat < 5)) return(FALSE)
  if((long > 120) || (long < -20)) return(FALSE)
  
  # Zuiderzee, the Netherlands is treated as a lake (thus not sea) but was historically an uninhabitable sea
  # Approximate very crudely as three rectangles
  if (within_rectangle(lat, long, 52.351, 52.648, 5.113, 5.573)){
    return(FALSE)
  }
  if (within_rectangle(lat, long, 52.785, 52.884, 4.883, 5.321)){
    return(FALSE)
  }
  if (within_rectangle(lat, long, 52.746, 52.678, 5.3, 5.565)){
    return(FALSE)
  }
  
  
  # Credit to: https://gis.stackexchange.com/questions/75033/given-lat-and-lon-identify-if-point-over-land-or-ocean-using-r
  points=expand.grid(long,lat)
  pts= st_as_sf(points, coords=1:2, crs=4326)
  land = !is.na(as.numeric(st_intersects(pts, world)))
  return(land)
}

# Returns a random location on land within a specified rectangle
random_location=function(latmin,latmax,longmin,longmax) {
  while (TRUE) {
    # Generate random points
    lat=runif(1,min=latmin,max=latmax)
    long=runif(1,min=longmin,max=longmax)
    # Check if point is over land
    land=is_land(lat,long)
    if (land) {
      return(list('lat'=lat, 'long'=long))
    }
  }
}

random_migration=function(latcenter,longcenter,k,theta, p) {
  # Use Zero-Inflated Gamma distribution
  # Zero-Component
  if (runif(1) < p){
    return(list('lat'=latcenter, 'long'=longcenter))
  }
  # Otherwise simulate a Gamma-distributed distance
  # New pt must be over land
  while (TRUE) {
    distance=rgamma(1,shape=k,scale=theta)
    for(i in 1:10){ # Make 10 attempts per distance
      angle=runif(1,min=0,max=2*pi)
      lat=latcenter+sin(angle)*distance
      long=longcenter+cos(angle)*distance
      land=is_land(lat, long)
      if (land) {
        return(list('lat'=lat, 'long'=long))
      }
    }
  }
}

# START OF SCRIPT
set.seed(5)

# Import Data
AncGeoSimulationsRects <- read.csv("Rectangles.csv")
AncData <- read.csv("Birthplaces.csv")


# The State column indicates known exactly (2), known within a rectangular area (1), not known (0)
AncData$State = numeric(nrow(AncData))
AncData$State[1:32] = 2

# Ancestors with a birthplace known only to be within a region (state 1)
for (i in 1:nrow(AncGeoSimulationsRects)) {
  loc=random_location(AncGeoSimulationsRects$MinLat[i],
                      AncGeoSimulationsRects$MaxLat[i],
                      AncGeoSimulationsRects$MinLong[i],
                      AncGeoSimulationsRects$MaxLong[i])
  AncData$Lat[AncGeoSimulationsRects$Row[i]]=loc$lat
  AncData$Long[AncGeoSimulationsRects$Row[i]]=loc$long
}




# Using known birthplaces, create a vector of distances between child and parent locations
distances=numeric(0)
gen_starts=c(32,96,224,480,992)
gen=5

for (i in 33:992) {
  if (i>=gen_starts[gen-3]) {
    gen=gen+1
  }
  
  # Assign State
  if (!is.na(AncData$Lat[i])) {
    if (i %in% AncGeoSimulationsRects$Row){
      AncData$State[i] = 1
    } else{
      AncData$State[i] = 2
    }
    # Calculate migration distance
    to_subtract=2^gen
    to_subtract=floor(0.5*(i-(gen_starts[gen-4])))+to_subtract
    change_lat = AncData$Lat[i] - AncData$Lat[i-to_subtract]
    change_long=AncData$Long[i] - AncData$Long[i-to_subtract]
    distance=sqrt(change_lat^2+change_long^2)
    if (!is.na(distance)) {
      distances=append(distances,distance)
    }
  }
}

# Extract positive distances
distancesP = distances[distances > 0]

# Use a gamma distribution to model positive distances
u=mean(distancesP)
s=var(distancesP)
theta=s/u
k=u/theta
p = mean(distances == 0) # Zero-Inflated component


# Use this distribution to fill-in the missing locations
gen=5
for (i in 33:992) {
  if (i>=gen_starts[gen-3]) {
    gen=gen+1
  }
  if (is.na(AncData$Lat[i])) {
    to_subtract=2^gen
    to_subtract=floor(0.5*(i-(gen_starts[gen-4])))+to_subtract
    angle=runif(1,min=0,max=2*pi)
    loc=random_migration(AncData$Lat[i-to_subtract],AncData$Long[i-to_subtract],k,theta,p)
    AncData$Lat[i]=loc$lat
    AncData$Long[i]=loc$long
  }
}


# Simulations of 512 per generation for gens 9-20
lons = matrix(0, nrow = 512, ncol = 12); lats = matrix(0, nrow = 512, ncol = 12)
lons[,1] = AncData$Long[481:992]; lats[,1] = AncData$Lat[481:992]
for(i in 2:12){
  for(j in 1:512){
    loc = random_migration(lats[j, (i-1)], lons[j, (i-1)],k,theta,p)
    lons[j,i] = loc[["long"]]
    lats[j,i] = loc[["lat"]]
  }
}


# Read in maps of Europe
map = st_read("countries.geojson")
map$land = 1

# Delete some western and southern hemisphere countries to speed up processing
map = map[-c(155:161,176:182),]


# Animation of Generations 5-20
lon = as.numeric(lons[,-1]); lat = as.numeric(lats[,-1])
# Append Gen 5-8
lon = append(lon, AncData$Long); lat = append(lat, AncData$Lat)

# Limits
xlim = c(min(lon)-0.5,max(lon)+0.5); ylim = c(min(lat)-0.5,max(lat)+0.5)
lims = SpatialPoints(coords = data.frame(x = xlim, y = ylim), proj4string = CRS("+proj=longlat +datum=WGS84"))


points = SpatialPoints(coords = data.frame(x = lon, y = lat), proj4string = CRS("+proj=longlat +datum=WGS84"))
points = st_as_sf(points)
points$gen = c(rep(10:20, each = 512), AncData$Generation)
points$state = as.factor(c(rep(0, 512*11), AncData$State))
levels(points$state) = c("Simulated", "Region Known", "Place Known")

animation = ggplot() + geom_sf(data = map, aes(fill=land),show.legend = FALSE) + geom_sf(data = points, aes(color=state),size=3) + coord_sf(xlim = coordinates(lims)[,1], ylim = coordinates(lims)[,2], expand = FALSE)+
  scale_fill_gradient(low = "#FFFFFF", high = "#FFFFFF") + scale_color_manual(labels = levels(points$state), values = c("#FF0000","#FFBB00","#00EE00")) + labs(title = 'Generation {closest_state}') +
  transition_states(gen, transition_length = 0) + theme(title = element_text(size=20), legend.title = element_blank(), legend.text = element_text(size=16))

animate(animation, duration = 20, fps = 4, width = 900, height = 1000, renderer = gifski_renderer())
anim_save("ancmap.gif")
