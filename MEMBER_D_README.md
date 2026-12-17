# CISC3017 Category 2｜成員 D 審閱包
Category2_Final_Report.pdf 是 12 頁英文合稿。作者與貢獻目前依小組角色標示，交稿前請各成員核對。

## 執行 Step 4 與重建報告
於此 README 所在目錄，在 Python 3.12 環境中執行：
```sh
python -m pip install -r requirements.txt
python project/04_improvement.py "/path/to/biostatistical pipeline"
python build_report.py
```
資料目錄應含 inclass_dataset.xlsx 和 out-of-class dataset.xlsx。若將整個 biostatistical pipeline 資料夾放在此 README 旁，可省略路徑。保留原工作簿列順序。已附前段結果，以上流程可直接執行。

## 方法與輸出
- Table 22 記錄三模型全資料擬合、固定模型跨樣本預測、逐折 SSE 和 RMSE。Table 23 以 20,091 筆交叉驗證預測計算整體 RMSE。每個表位僅進入一個測試折，seed 42 用於同大小群組排序。
- Table 24 包含 out-only 的 TRA/TRB 與 MHCI/MHCII 分層人數、平均長度與標準差。Table 25 報告按表位聚類的三明治共變異數和病毒別鏈差異的 95% 區間（表中為對比估計及區間）。
- 加法基線包含病毒、鏈和 MHC。擴展模型增加 Score>0 和病毒×鏈。混合模型沿用全部擴展項，另加表位隨機截距，以剖面限制最大概似法估計變異比。新表位的偏移量取零。
- Figures 10–12 和 Tables 22–25 由 Step 4 產生。正文圖表按出現順序重新編號。

## 早期步驟
步驟 1–3 的既有腳本、表 1–21 和圖 1–9 取自 anonymousfeline/cisc3017proj 的版本 465c3fcafc1685f9c62b0dcaf53ee263879013f1。如需重跑原有分析，可在獨立環境安裝 project/requirements.txt，將 biostatistical pipeline 放在此 README 旁，依序執行：
```sh
python project/01_eda.py
python project/02_baseline.py
python project/03_transfer.py
python project/test_transfer.py -v
```
## 小組貢獻（待成員核對）
David：資料探索、清理與可重現性。B：課內基線與統計檢驗。C：跨資料集遷移及重疊敏感性。D：協變量與分層、表位聚類推論、混合模型、分組交叉驗證、限制討論與合稿。
