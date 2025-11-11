from qgis.core import (
    QgsApplication, QgsProject, QgsRasterLayer, QgsVectorLayer,
    QgsRasterCalculator, QgsRasterCalculatorEntry
)
from qgis.PyQt.QtCore import QVariant
import processing, os
from osgeo import gdal
import numpy as np

QgsApplication.setPrefixPath("C:/OSGeo4W64/apps/qgis", True)
app = QgsApplication([], True)
QgsApplication.initQgis()
project = QgsProject.instance()

aoi = QgsVectorLayer(r'C:/data/polygon.shp', 'AOI', 'ogr')
project.addMapLayer(aoi)

path1 = r'C:/data/date1'
path2 = r'C:/data/date2'

b4_1 = QgsRasterLayer(os.path.join(path1, 'sentinel_band4.tif'), 'B4_1')
b8_1 = QgsRasterLayer(os.path.join(path1, 'sentinel_band8.tif'), 'B8_1')
b4_2 = QgsRasterLayer(os.path.join(path2, 'sentinel_band4.tif'), 'B4_2')
b8_2 = QgsRasterLayer(os.path.join(path2, 'sentinel_band8.tif'), 'B8_2')

for r in (b4_1, b8_1, b4_2, b8_2):
    project.addMapLayer(r)

def ndwi_calc(out_path, b4, b8):
    e1 = QgsRasterCalculatorEntry(); e1.ref = 'B4@1'; e1.raster = b4; e1.bandNumber = 1
    e2 = QgsRasterCalculatorEntry(); e2.ref = 'B8@1'; e2.raster = b8; e2.bandNumber = 1
    expr = '(B4@1 - B8@1) / (B4@1 + B8@1 + 1e-9)'
    calc = QgsRasterCalculator(expr, out_path, 'GTiff',
                               b4.extent(), b4.width(), b4.height(), [e1, e2])
    calc.processCalculation()
    return QgsRasterLayer(out_path, os.path.basename(out_path))

def mask_calc(out_path, ndwi_layer, thresh=0.3):
    e = QgsRasterCalculatorEntry(); e.ref = 'N@1'; e.raster = ndwi_layer; e.bandNumber = 1
    expr = f'("N@1" > {thresh}) * 1'
    calc = QgsRasterCalculator(expr, out_path, 'GTiff',
                               ndwi_layer.extent(), ndwi_layer.width(), ndwi_layer.height(), [e])
    calc.processCalculation()
    return QgsRasterLayer(out_path, os.path.basename(out_path))

def pixel_area(layer):
    x = layer.extent().width() / layer.width()
    y = layer.extent().height() / layer.height()
    return abs(x * y)

def zonal_sum(mask_layer, prefix):
    params = {
        'INPUT_RASTER': mask_layer.source(),
        'RASTER_BAND': 1,
        'INPUT_VECTOR': aoi,
        'COLUMN_PREFIX': prefix,
        'STATISTICS': [1]
    }
    processing.run("qgis:zonalstatistics", params)
    aoi.updateFields()
    f = next(aoi.getFeatures())
    return float(f[prefix + 'sum'])

USE_OTSU = False
FIXED_THR = 0.3

def otsu_threshold(path):
    ds = gdal.Open(path)
    band = ds.GetRasterBand(1)
    arr = band.ReadAsArray().astype(np.float32)
    nodata = band.GetNoDataValue()
    if nodata is not None:
        arr = np.where(arr == nodata, np.nan, arr)
    a = arr[np.isfinite(arr)]
    hist, bin_edges = np.histogram(a, bins=256, range=(np.nanmin(a), np.nanmax(a)))
    prob = hist.astype(np.float64) / hist.sum()
    cum_prob = np.cumsum(prob)
    bins = (bin_edges[:-1] + bin_edges[1:]) / 2.0
    cum_mean = np.cumsum(prob * bins)
    m = cum_mean[-1]
    num = (m * cum_prob - cum_mean) ** 2
    den = cum_prob * (1.0 - cum_prob)
    sigma_b2 = np.divide(num, den, out=np.zeros_like(num), where=den>0)
    return float(bins[np.argmax(sigma_b2)])

tmp_dir = r'C:/data/tmp'
os.makedirs(tmp_dir, exist_ok=True)

ndwi1 = ndwi_calc(os.path.join(tmp_dir, 'ndwi_1.tif'), b4_1, b8_1)
ndwi2 = ndwi_calc(os.path.join(tmp_dir, 'ndwi_2.tif'), b4_2, b8_2)

if USE_OTSU:
    thr1 = otsu_threshold(ndwi1.source())
    thr2 = otsu_threshold(ndwi2.source())
else:
    thr1 = FIXED_THR
    thr2 = FIXED_THR

mask1 = mask_calc(os.path.join(tmp_dir, 'mask_1.tif'), ndwi1, thresh=thr1)
mask2 = mask_calc(os.path.join(tmp_dir, 'mask_2.tif'), ndwi2, thresh=thr2)

project.addMapLayer(ndwi1); project.addMapLayer(ndwi2)
project.addMapLayer(mask1); project.addMapLayer(mask2)

pa1 = pixel_area(mask1)
pa2 = pixel_area(mask2)

sum1 = zonal_sum(mask1, 'w1_')
sum2 = zonal_sum(mask2, 'w2_')

area1 = sum1 * pa1
area2 = sum2 * pa2
diff = area2 - area1

print("Площадь затопления на 1-м снимке:", area1)
print("Площадь затопления на 2-м снимке:", area2)
print("Разница (2-й минус 1-й):", diff)

QgsApplication.exitQgis()
