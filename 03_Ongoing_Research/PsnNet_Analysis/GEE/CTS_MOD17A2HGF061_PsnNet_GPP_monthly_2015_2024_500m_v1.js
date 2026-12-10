// CTS MOD17A2HGF.061 | 2015-2024 | 500 m station buffers
// One row = station x calendar month. No smoothing or animal analysis.
// Main PsnNet/GPP: kg C m-2 month-1, mean over pixels valid ALL month.
// Cross-month allocation assumes a constant daily rate within each composite.
// NASA C6.1 User Guide Table 4.1 valid ranges: PsnNet [-30000,30000],
// Gpp [0,30000], scale 0.0001. Fill codes 32761-32767 are excluded.
// HGF inputs are already gap-filled: retain valid values, report QA separately.
// QA flags describe inherited LAI/FPAR inputs, not independent carbon accuracy.

var ASSET = 'projects/cetacean17121/assets/CTS_2015_2024_GEE';
var PRODUCT = 'MODIS/061/MOD17A2HGF';
var START_YEAR = 2015;
var END_YEAR = 2024;
var BUFFER_M = 500;
var NAME = 'CTS_MOD17A2HGF061_PsnNet_GPP_monthly_2015_2024_500m_v1';
var points = ee.FeatureCollection(ASSET);
var stations = points.map(function(f) {
  return ee.Feature(f.geometry().buffer(BUFFER_M, 1), {
    station_id: f.get('id'), site: f.get('site'), area: f.get('area'),
    altitude: f.get('altitude'), alt_zone: f.get('alt_zone')
  });
});
var start = ee.Date.fromYMD(START_YEAR, 1, 1);
var end = ee.Date.fromYMD(END_YEAR + 1, 1, 1);
var source = ee.ImageCollection(PRODUCT).filterDate(start, end)
  .select(['PsnNet', 'Gpp', 'Psn_QC']).sort('system:time_start');
var projection = ee.Image(source.first()).select('PsnNet').projection();
// Use the product's exact native nominal-500m grid; do not resample to 250m.
var zero = ee.Image(source.first()).select('PsnNet').multiply(0)
  .unmask(0).toDouble();
var prepared = source.map(function(img) {
  var s = ee.Date(img.get('system:time_start'));
  var nextYear = ee.Date.fromYMD(ee.Number(s.get('year')).add(1), 1, 1);
  var e = ee.Date(s.advance(8, 'day').millis().min(nextYear.millis()));
  var p = img.select('PsnNet');
  var g = img.select('Gpp');
  // Common valid support for directly comparable PsnNet and GPP.
  var valid = p.gte(-30000).and(p.lte(30000))
    .and(g.gte(0)).and(g.lte(30000))
    .and(p.mask()).and(g.mask()).unmask(0).rename('valid');
  var q = img.select('Psn_QC');
  var qKnown = q.mask().and(q.neq(255)).unmask(0).and(valid);
  var good = q.bitwiseAnd(1).eq(0)
    .and(q.rightShift(5).bitwiseAnd(7).lte(1))
    .unmask(0).and(qKnown);
  var cloud = q.rightShift(3).bitwiseAnd(3);
  var cloudy = cloud.eq(1).or(cloud.eq(2)).unmask(0).and(qKnown);
  return p.multiply(0.0001).updateMask(valid).rename('PsnNet')
    .addBands(g.multiply(0.0001).updateMask(valid).rename('GPP'))
    .addBands(valid).addBands(qKnown.rename('qa_known'))
    .addBands(good.rename('qa_good')).addBands(cloudy.rename('qa_cloud'))
    .set({t_start: s.millis(), t_end: e.millis(),
      composite_days: e.difference(s, 'day'), 'system:time_start': s.millis()});
});
var sumNames = ['p_sum', 'g_sum', 'valid_days', 'qa_days', 'good_days', 'cloud_days'];
var seed = ee.Image.cat(sumNames.map(function(n) { return zero.rename(n); }));
var reducer = ee.Reducer.mean().combine({reducer2: ee.Reducer.count(), sharedInputs: true});

function extractMonth(offset, regions) {
  var ms = start.advance(offset, 'month');
  var me = ms.advance(1, 'month');
  var days = me.difference(ms, 'day');
  var overlap = prepared.filter(ee.Filter.lt('t_start', me.millis()))
    .filter(ee.Filter.gt('t_end', ms.millis()));
  var weighted = overlap.map(function(img) {
    var a = ee.Number(img.get('t_start')).max(ms.millis());
    var b = ee.Number(img.get('t_end')).min(me.millis());
    var n = b.subtract(a).divide(86400000);
    var weight = n.divide(ee.Number(img.get('composite_days')));
    return img.select('PsnNet').multiply(weight).unmask(0).rename('p_sum')
      .addBands(img.select('GPP').multiply(weight).unmask(0).rename('g_sum'))
      .addBands(img.select('valid').multiply(n).rename('valid_days'))
      .addBands(img.select('qa_known').multiply(n).rename('qa_days'))
      .addBands(img.select('qa_good').multiply(n).rename('good_days'))
      .addBands(img.select('qa_cloud').multiply(n).rename('cloud_days'));
  });
  var totals = ee.ImageCollection.fromImages([seed]).merge(weighted).sum();
  var vd = totals.select('valid_days');
  var complete = vd.gte(days.subtract(1e-6));
  var any = vd.gt(0);
  var monthly = totals.select('p_sum').updateMask(complete).rename('PsnNet')
    .addBands(totals.select('g_sum').updateMask(complete).rename('GPP'))
    .addBands(complete.rename('complete_fraction'))
    .addBands(any.rename('any_fraction'))
    .addBands(vd.divide(days).rename('pixel_day_fraction'))
    .addBands(vd.updateMask(any).rename('valid_days_any'))
    .addBands(totals)
    .addBands(zero.add(1).rename('grid'));
  var result = monthly.reduceRegions({collection: regions, reducer: reducer,
    crs: projection, tileScale: 4});
  return result.map(function(f) {
    var validDaysMean = ee.Number(f.get('valid_days_mean'));
    var qaDaysMean = ee.Number(f.get('qa_days_mean'));
    var fraction = ee.Number(f.get('complete_fraction_mean'));
    return ee.Feature(null, {
      station_id: f.get('station_id'), year: ms.get('year'), month: ms.get('month'),
      date: ms.format('YYYY-MM-dd'), days_in_month: days,
      PsnNet: f.get('PsnNet_mean'), GPP: f.get('GPP_mean'),
      PsnNet_daily: ee.Algorithms.If(fraction.gt(0), ee.Number(f.get('PsnNet_mean')).divide(days), null),
      GPP_daily: ee.Algorithms.If(fraction.gt(0), ee.Number(f.get('GPP_mean')).divide(days), null),
      // Auxiliary rates pool ALL available pixel-days, including incomplete pixels.
      PsnNet_available_daily: ee.Algorithms.If(validDaysMean.gt(0), ee.Number(f.get('p_sum_mean')).divide(validDaysMean), null),
      GPP_available_daily: ee.Algorithms.If(validDaysMean.gt(0), ee.Number(f.get('g_sum_mean')).divide(validDaysMean), null),
      complete_pixel_count: f.get('PsnNet_count'), grid_pixel_count: f.get('grid_count'),
      complete_buffer_fraction: fraction, any_data_buffer_fraction: f.get('any_fraction_mean'),
      valid_pixel_day_fraction: f.get('pixel_day_fraction_mean'),
      mean_valid_days_where_any: f.get('valid_days_any_mean'),
      qa_known_fraction: ee.Algorithms.If(validDaysMean.gt(0), qaDaysMean.divide(validDaysMean), null),
      qa_good_fraction: ee.Algorithms.If(qaDaysMean.gt(0), ee.Number(f.get('good_days_mean')).divide(qaDaysMean), null),
      qa_cloud_fraction: ee.Algorithms.If(qaDaysMean.gt(0), ee.Number(f.get('cloud_days_mean')).divide(qaDaysMean), null),
      source_composites: overlap.size(),
      data_status: ee.Algorithms.If(fraction.gt(0), 'HAS_COMPLETE_MONTH_PIXELS',
        ee.Algorithms.If(validDaysMean.gt(0), 'PARTIAL_ONLY', 'NO_VALID_DATA')),
      site: f.get('site'), area: f.get('area'), altitude: f.get('altitude'), alt_zone: f.get('alt_zone'),
      buffer_m: BUFFER_M, product: PRODUCT,
      unit: 'kg C m-2 month-1', daily_unit: 'kg C m-2 day-1',
      monthly_method: 'overlap_days_prorated_complete_pixel_mean',
      qa_policy: 'HGF_valid_range_no_extra_QA_mask'
    });
  });
}
var offsets = ee.List.sequence(0, end.difference(start, 'month').subtract(1));
var monthlyTable = ee.FeatureCollection(offsets.map(function(i) {
  return extractMonth(i, stations);
})).flatten();
var columns = ['station_id','year','month','date','PsnNet','GPP','PsnNet_daily','GPP_daily',
  'PsnNet_available_daily','GPP_available_daily','days_in_month','source_composites',
  'complete_pixel_count','grid_pixel_count','complete_buffer_fraction','any_data_buffer_fraction',
  'valid_pixel_day_fraction','mean_valid_days_where_any','qa_known_fraction','qa_good_fraction',
  'qa_cloud_fraction','data_status','site','area','altitude','alt_zone','buffer_m','product',
  'unit','daily_unit','monthly_method','qa_policy'];
print('Station count', stations.size());
print('Unique non-null station IDs', stations.aggregate_count_distinct('station_id'));
print('Expected output rows', stations.size().multiply(offsets.size()));
print('Images by year', ee.List.sequence(START_YEAR, END_YEAR).map(function(y) {
  return ee.Number(y).format('%d').cat(': ').cat(source.filterDate(
    ee.Date.fromYMD(y,1,1), ee.Date.fromYMD(ee.Number(y).add(1),1,1)).size().format('%d'));
}).join(' | '));
print('Preview: January 2015, first 5 stations', extractMonth(0, stations.limit(5)));
Map.centerObject(points, 7);
Map.addLayer(points, {color:'red'}, 'CTS stations');
Export.table.toDrive({collection: monthlyTable, description: NAME, folder: 'GEE',
  fileNamePrefix: NAME, fileFormat: 'CSV', selectors: columns});
