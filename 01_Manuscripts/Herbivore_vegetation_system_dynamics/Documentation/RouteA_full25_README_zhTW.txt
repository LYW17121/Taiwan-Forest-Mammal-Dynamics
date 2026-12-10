Route A — 25 個生態存量的雙向植食動物—植被模型（2026-11-22）

這是已實際運算的「機制與情境模擬」版本，不是已經過野外資料校正的預測模型，也不是原始 STELLA .stmx 的直接匯出／逐項還原。

主模型：5 海拔帶 × [3 功能型動物狀態（大型廣食、選擇性小型、混合中型） + 2 植被資源存量（幼嫩與較成熟）] = 25 stocks。
三個動物功能型共享兩個資源池；取食會減少資源；資源可及性反過來影響動物的出生／死亡；另有狩獵、資源成熟轉移、植被損失與可選擇的相鄰海拔交換。

臺灣實證輸入：
- animal_RAI_2015_2024_monthly_long_v3(2).csv：2016–2023，逐月相機偵測與有效工時，按物種與海拔分帶製作季節性模式。
- CTS_IRG_monthly_EVI_based_fitOK(3).csv：同期間 5 海拔帶月尺度綠化型態，作為植被生長的時間形狀。
- Table_zone_slopes_main_for_manuscript_v3(2).csv：Chapter 1 log(RAI+1) 各物種×海拔年度斜率，僅以可調係數 γ 進入「相對使用強度」情境，不是族群自然成長率。

已執行：
- 7 種比較情境 × 5 海拔帶 = 35 zone-scenarios。
- 基準、取消資源對動物人口統計的回饋、線性消耗函數、同質取食功能型 × 5 海拔帶。
- 320 組 Latin-hypercube 參數 × 3 個 RAI 趨勢轉換設定 × 5 海拔帶 = 4,800 組 zone-scenario 模擬。
- 11 參數全域 Rank-Spearman 敏感度（不是 Sobol 或 Morris）。
- Chapter 1 β 斜率估計的高低界值輸入情境。β 的 95% CI 當確定性的上下界，不當成機率分布。
- Δt = 0.5、0.25、0.125、0.0625 個月數值步長比較與零動物測試。

報告：RouteA_Full25_Coupled_Model_Results_Report_20261122.docx
總表：RouteA_Full25_Model_Results_20261122.xlsx
程式：routeA_full25_model.py（需 Python 3、numpy、pandas、scipy、matplotlib）
CSV 與圖表在 RouteA_full25_outputs/ 子資料夾。

再現方式：
1. 把上述三個來源 CSV 與 routeA_full25_model.py 放在同一目錄。
2. 執行 python routeA_full25_model.py。
3. 結果將建立 RouteA_full25_outputs/。

「文獻支持」的範圍：
- Clauss et al. 2007 的攝食量體重尺度指數約 0.76，提供候選功能差異。
- 臺灣山羌樹葉選擇試驗與全球 HerbiTraits 支持不同取食功能與選擇性機制。
- 目前 150 / 10 / 35 kg 是模型功能型的例示參考體重值，並非這份分析重估的三物種實測平均體重。
- 攝食基準、出生死亡、容量、植物生長、食性選擇比例及 IRG→生長的係數，目前都是假設值或指定範圍，不可在論文寫成已完成文獻參數校正。

優先限制：沒有足以由 RAI 換算密度的偵測模型、直接可食生物量、攝食率及區域人口統計觀測；不同海拔帶的規模以標準化單位比較；2024–2040 年是固定季節訊號與 2023 年使用強度的條件式後續情境，非未來預測。

主要參考：
Clauss et al. (2007) https://doi.org/10.1016/j.cbpa.2007.05.024
Lundgren et al. (2021) https://doi.org/10.1038/s41597-020-00788-5
林美峰等（2017） https://www.tfri.gov.tw/en/News_Content2.aspx?n=7589&s=15255
Owen-Smith (2002) https://doi.org/10.1016/S0304-3800(01)00521-X
