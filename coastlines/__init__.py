import geopandas as gpd

# Outputs are written with to_file(schema=...), which only geopandas' Fiona
# engine supports (geopandas >=1.0 defaults to pyogrio).
gpd.options.io_engine = "fiona"
