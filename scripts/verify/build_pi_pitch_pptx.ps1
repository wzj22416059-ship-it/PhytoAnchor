# Build native 16:9 Microsoft PowerPoint (.pptx) for PhytoAnchor PI Pitch
# Uses Windows Microsoft PowerPoint COM Automation (zero external Python deps).

param(
    [string]$OutPptx = "D:\Gemini Workspace\phytoanchor\reports\PhytoAnchor_PI_Pitch_2026-12-08_v2.pptx",
    [string]$PreviewDir = "C:\Users\HP\.gemini\antigravity\brain\02e71427-5d8e-41a5-a533-922f4307e50d\scratch\ppt_preview_v2"
)

$ErrorActionPreference = "Stop"

# Helper: RGB (R, G, B) -> Office BGR integer
function Rgb([int]$r, [int]$g, [int]$b) {
    return $r + ($g * 256) + ($b * 65536)
}

# Palette (Botanical Academic Clean)
$C_DARK_GREEN = Rgb 20 69 47      # #14452F Deep Forest
$C_MID_GREEN  = Rgb 46 125 91     # #2E7D5B Sage Accent
$C_LIGHT_GRN  = Rgb 232 243 238   # #E8F3EE Soft Mint Tint
$C_TOMATO     = Rgb 217 78 52     # #D94E34 Tomato Coral Accent
$C_LIGHT_TOM  = Rgb 253 239 235   # #FDEFEB Soft Coral Tint
$C_NAVY       = Rgb 30 41 59      # #1E293B Dark Slate Text
$C_MUTED      = Rgb 90 104 118    # #5A6876 Muted Gray Text
$C_BG         = Rgb 248 250 249   # #F8FAF9 Ivory Canvas
$C_WHITE      = Rgb 255 255 255
$C_BORDER     = Rgb 214 226 220   # #D6E2DC Soft Card Border
$C_AMBER      = Rgb 217 119 6     # #D97706 Highlight Amber
$C_LIGHT_AMB  = Rgb 254 246 230   # #FEF6E6 Soft Amber Tint
$C_SLATE_BAR  = Rgb 148 163 184   # #94A3B8 Neutral Bar

$FONT = "Microsoft YaHei"

# PowerPoint enum constants
$ppLayoutBlank = 12
$msoShapeRectangle = 1
$msoShapeRoundedRectangle = 5
$msoShapeRightArrow = 33
$msoFalse = 0
$msoTrue = -1
$ppAlignLeft = 1
$ppAlignCenter = 2
$ppAlignRight = 3
$msoAnchorTop = 1
$msoAnchorMiddle = 3

$ppt = New-Object -ComObject PowerPoint.Application
try {
    $pres = $ppt.Presentations.Add($msoFalse)
    $pres.PageSetup.SlideWidth = 960
    $pres.PageSetup.SlideHeight = 540

    function New-CleanSlide([int]$idx, [int]$bgColor = $C_BG) {
        $s = $pres.Slides.Add($idx, $ppLayoutBlank)
        $s.FollowMasterBackground = $msoFalse
        $s.Background.Fill.Solid()
        $s.Background.Fill.ForeColor.RGB = $bgColor
        return $s
    }

    function Add-Rect($slide, [double]$l, [double]$t, [double]$w, [double]$h, [int]$fillRgb, [int]$lineRgb = -1, [bool]$rounded = $true) {
        $type = if ($rounded) { $msoShapeRoundedRectangle } else { $msoShapeRectangle }
        $sh = $slide.Shapes.AddShape($type, $l, $t, $w, $h)
        if ($rounded) { $sh.Adjustments.Item(1) = 0.04 }
        $sh.Fill.Solid()
        $sh.Fill.ForeColor.RGB = $fillRgb
        if ($lineRgb -ge 0) {
            $sh.Line.Visible = $msoTrue
            $sh.Line.ForeColor.RGB = $lineRgb
            $sh.Line.Weight = 1.0
        } else {
            $sh.Line.Visible = $msoFalse
        }
        return $sh
    }

    function Add-Text($slide, [double]$l, [double]$t, [double]$w, [double]$h, [string]$text, [double]$size = 14, [int]$rgb = $C_NAVY, [bool]$bold = $false, [int]$align = $ppAlignLeft, [int]$valign = $msoAnchorTop) {
        $tb = $slide.Shapes.AddTextbox(1, $l, $t, $w, $h)
        $tf = $tb.TextFrame
        $tf.WordWrap = $msoTrue
        $tf.MarginLeft = 4; $tf.MarginRight = 4; $tf.MarginTop = 2; $tf.MarginBottom = 2
        $tf.VerticalAnchor = $valign
        $tr = $tf.TextRange
        $tr.Text = $text
        $tr.Font.Name = $FONT
        $tr.Font.NameFarEast = $FONT
        $tr.Font.Size = $size
        $tr.Font.Color.RGB = $rgb
        $tr.Font.Bold = if ($bold) { $msoTrue } else { $msoFalse }
        $tr.ParagraphFormat.Alignment = $align
        return $tb
    }

    function Add-Header($slide, [string]$tag, [string]$title, [int]$pageNum) {
        # Top thin accent strip
        Add-Rect $slide 0 0 960 6 $C_DARK_GREEN -1 $false | Out-Null
        # Tag pill
        $pill = Add-Rect $slide 36 22 145 22 $C_LIGHT_GRN -1 $true
        $pill.Adjustments.Item(1) = 0.4
        Add-Text $slide 36 23 145 20 $tag 10 $C_DARK_GREEN $true $ppAlignCenter $msoAnchorMiddle | Out-Null
        # Title
        Add-Text $slide 36 48 888 38 $title 23 $C_DARK_GREEN $true | Out-Null
        # Divider line
        Add-Rect $slide 36 90 888 1.5 $C_BORDER -1 $false | Out-Null
        # Footer
        Add-Text $slide 36 512 600 20 "PhytoAnchor  |  植物公共转录组双锚定基准项目汇报 (2026-12-08 v2 · 含真实番茄实证)" 9.5 $C_MUTED $false | Out-Null
        Add-Text $slide 860 512 64 20 "$pageNum / 8" 9.5 $C_MUTED $true $ppAlignRight | Out-Null
    }

    # =========================================================================
    # SLIDE 1: COVER
    # =========================================================================
    $s1 = New-CleanSlide 1 $C_DARK_GREEN
    # Decorative subtle geometric bars on right
    Add-Rect $s1 730 0 230 540 (Rgb 15 54 37) -1 $false | Out-Null
    Add-Rect $s1 730 0 6 540 $C_TOMATO -1 $false | Out-Null
    # Top badge
    $b1 = Add-Rect $s1 56 68 235 28 $C_TOMATO -1 $true
    $b1.Adjustments.Item(1) = 0.45
    Add-Text $s1 56 70 235 24 "PHASE 1 闭环  ·  PHASE 2 立项汇报" 11 $C_WHITE $true $ppAlignCenter $msoAnchorMiddle | Out-Null
    # Main Title
    Add-Text $s1 56 122 650 110 "PhytoAnchor`r`n植物公共转录组「暗数据」双锚定框架" 36 $C_WHITE $true | Out-Null
    # Subtitle
    Add-Text $s1 56 246 640 62 "已完成 71 篇文献审计、91 项防泄露测试与真实番茄 FASTQ/RNA-SNP 首证`r`n现申请 `$25 (≈¥180) AWS us-east-1 预算，一键扩展至 272 样本 / 71 研究全量基准" 16 (Rgb 205 230 218) $false | Out-Null
    # Bottom metadata strip
    Add-Rect $s1 56 355 620 1.5 (Rgb 60 115 88) -1 $false | Out-Null
    Add-Text $s1 56 376 620 96 "主战物种：番茄 (Solanum lycopersicum)  |  对照物种：玉米 (Zea mays)`r`n代码与账本仓库：github.com/wzj22416059-ship-it/PhytoAnchor`r`n汇报日期：2026 年 12 月 8 日（v2 · 纳入真实番茄实测证据）" 13 (Rgb 190 218 205) $false | Out-Null
    # Right side KPI stack
    $k1 = Add-Rect $s1 762 96 168 95 (Rgb 26 82 57) (Rgb 62 128 98) $true
    Add-Text $s1 772 108 148 38 "0.940" 28 $C_WHITE $true $ppAlignCenter | Out-Null
    Add-Text $s1 772 150 148 34 "真实番茄 RNA-SNP`r`n跨研究 AUROC (p=1.19e-6)" 10 (Rgb 200 228 214) $false $ppAlignCenter | Out-Null

    $k2 = Add-Rect $s1 762 214 168 95 (Rgb 26 82 57) (Rgb 62 128 98) $true
    Add-Text $s1 772 226 148 38 "11.7×" 28 $C_WHITE $true $ppAlignCenter | Out-Null
    Add-Text $s1 772 268 148 34 "真实 head vs seqtk`r`np95 偏差 (11.3% > 2×)" 10 (Rgb 200 228 214) $false $ppAlignCenter | Out-Null

    $k3 = Add-Rect $s1 762 332 168 95 $C_TOMATO -1 $true
    Add-Text $s1 772 344 148 38 "`$25" 30 $C_WHITE $true $ppAlignCenter | Out-Null
    Add-Text $s1 772 386 148 34 "申请总预算 (≈¥180)`r`n272 样本替代本地 21.3 天" 10 $C_WHITE $true $ppAlignCenter | Out-Null

    # =========================================================================
    # SLIDE 2: PROBLEM & LITERATURE GAPS
    # =========================================================================
    $s2 = New-CleanSlide 2
    Add-Header $s2 "01  背景与痛点" "为什么公共植物 RNA-seq 「看似庞大、实则不可直接复用」？" 2

    # 3 KPI Cards
    Add-Rect $s2 36 108 282 146 $C_WHITE $C_BORDER $true | Out-Null
    Add-Rect $s2 36 108 282 6 $C_TOMATO -1 $false | Out-Null
    Add-Text $s2 52 122 250 42 "76%" 34 $C_TOMATO $true | Out-Null
    Add-Text $s2 52 168 250 24 "公共研究缺失建库协议记录" 13 $C_NAVY $true | Out-Null
    Add-Text $s2 52 194 250 52 "茄科植物中 poly(A) 与去 rRNA 文库的叶绿体读取占比相差 0% vs 51% (Choi 2026)，混用直接引入数百假差异基因。" 10.5 $C_MUTED | Out-Null

    Add-Rect $s2 339 108 282 146 $C_WHITE $C_BORDER $true | Out-Null
    Add-Rect $s2 339 108 282 6 $C_DARK_GREEN -1 $false | Out-Null
    Add-Text $s2 355 122 250 42 "V = 0.822" 34 $C_DARK_GREEN $true | Out-Null
    Add-Text $s2 355 168 250 24 "番茄品种 × 研究极端共线" 13 $C_NAVY $true | Out-Null
    Add-Text $s2 355 194 250 52 "四大主力品种 (MM/M82/MT/AC) 全库仅 2 个研究同框；传统跨批校正会把品种真差异当批次效应抹平。" 10.5 $C_MUTED | Out-Null

    Add-Rect $s2 642 108 282 146 $C_WHITE $C_BORDER $true | Out-Null
    Add-Rect $s2 642 108 282 6 $C_AMBER -1 $false | Out-Null
    Add-Text $s2 658 122 250 42 "47% vs 4%" 32 $C_AMBER $true | Out-Null
    Add-Text $s2 658 168 250 24 "组织方差远压倒个体遗传差异" 13 $C_NAVY $true | Out-Null
    Add-Text $s2 658 194 250 52 "GTEx 拆解显示组织占方差 47%、个体仅 4% (Melé 2015)；无组织约束或同研究随机切分会严重虚高品种分类。" 10.5 $C_MUTED | Out-Null

    # Bottom Box: 5 Literature Evidence Gaps
    Add-Rect $s2 36 274 888 222 $C_WHITE $C_BORDER $true | Out-Null
    Add-Rect $s2 36 274 8 222 $C_MID_GREEN -1 $false | Out-Null
    Add-Text $s2 60 286 840 28 "71 篇核验文献（42 篇全文精读）锁定的 PhytoAnchor 可发表科学缺口" 15 $C_DARK_GREEN $true | Out-Null
    $gapsText = @"
• 缺口 #1（核心方法学）：高 Cramér's V (>0.65) + 零样本重叠下，跨研究品种表达分类究竟掉点多少？现有植物研究 (Wu 2024) 仅做随机 7:3 切分，未测留一研究 (LOSO)。
• 缺口 #2（番茄物种空白）：番茄大规模公共 bulk RNA-seq 尚无跨研究多品种分类与混系筛查基准（拟南芥已用 RNA-SNP 抓出 10.5% 混系，Schmid 2025 eLife）。
• 缺口 #3（工程抽样空白）：Illumina FASTQ 开头 head 截断 vs 整文件 seqtk 均匀抽样到底造成多大 TPM/SNP 偏差，文献仅有定性警诫，缺乏实测对照数据。
• 缺口 #4（H2 边界空白）：固定 DNA/RNA-SNP 遗传身份后，存量公共 bulk mRNA 表达谱在组织、发育、胁迫与突变状态上的独立上下文增量边界尚未量化。
"@
    Add-Text $s2 60 320 845 166 $gapsText 12 $C_NAVY $false | Out-Null

    # =========================================================================
    # SLIDE 3: PHASE 1 ACHIEVEMENT 1 — T01 CLEANING & TOMATO RESCUE
    # =========================================================================
    $s3 = New-CleanSlide 3
    Add-Header $s3 "02  第一阶段成果 ①" "T01 全量数据清洗：揪出三物种严重污染，抢救 549 份番茄果实样本" 3

    # Left Card: Cleaning Table
    Add-Rect $s3 36 108 456 388 $C_WHITE $C_BORDER $true | Out-Null
    Add-Text $s3 52 120 424 26 "三物种非 Bulk / 异源生物硬剔除汇总" 14 $C_DARK_GREEN $true | Out-Null

    $tblShape = $s3.Shapes.AddTable(5, 4, 52, 154, 424, 175)
    $tbl = $tblShape.Table
    $headers = @("数据集", "原始数", "洁净 Bulk", "剔除数 / 关键污染")
    $rowsData = @(
        @("番茄 Tomato", "3,261", "3,206", "55 (34 线虫 + 21 单细胞)"),
        @("玉米 Maize", "7,589", "6,789", "800 (ChIP/ATAC/真菌等)"),
        @("水稻 Rice", "11,730", "9,803", "1,927 (775 ChIP/237 BS)"),
        @("p1_manifest_300", "291", "283", "8 (2 scRNA/2 smRNA/4 病原)")
    )
    for ($c = 1; $c -le 4; $c++) {
        $cell = $tbl.Cell(1, $c)
        $cell.Shape.Fill.Solid(); $cell.Shape.Fill.ForeColor.RGB = $C_DARK_GREEN
        $cell.Shape.TextFrame.TextRange.Text = $headers[$c-1]
        $cell.Shape.TextFrame.TextRange.Font.Name = $FONT
        $cell.Shape.TextFrame.TextRange.Font.Size = 10.5
        $cell.Shape.TextFrame.TextRange.Font.Bold = $msoTrue
        $cell.Shape.TextFrame.TextRange.Font.Color.RGB = $C_WHITE
    }
    for ($r = 0; $r -lt 4; $r++) {
        for ($c = 1; $c -le 4; $c++) {
            $cell = $tbl.Cell($r+2, $c)
            $cell.Shape.Fill.Solid()
            $cell.Shape.Fill.ForeColor.RGB = if ($r % 2 -eq 0) { $C_WHITE } else { $C_LIGHT_GRN }
            $cell.Shape.TextFrame.TextRange.Text = $rowsData[$r][$c-1]
            $cell.Shape.TextFrame.TextRange.Font.Name = $FONT
            $cell.Shape.TextFrame.TextRange.Font.Size = 10
            $cell.Shape.TextFrame.TextRange.Font.Color.RGB = $C_NAVY
        }
    }
    $tbl.Columns.Item(1).Width = 105
    $tbl.Columns.Item(2).Width = 58
    $tbl.Columns.Item(3).Width = 66
    $tbl.Columns.Item(4).Width = 195

    Add-Rect $s3 52 346 424 134 $C_LIGHT_TOM -1 $true | Out-Null
    Add-Text $s3 66 356 396 24 "为什么选番茄作为主战物种？" 13 $C_TOMATO $true | Out-Null
    Add-Text $s3 66 382 396 90 "• 本实验室主攻番茄，生物学先验与验证资源最完备；`r`n• 无参考基因型垄断陷阱（Heinz 1706 仅 22 样本，远优于玉米 B73 占 60%）；`r`n• 五大核心器官均衡（叶/果/根/茎/花），且拥有 15 个天然 WT vs 突变体配对研究。" 10.5 $C_NAVY | Out-Null

    # Right Stack: 3 Breakthrough Cards
    Add-Rect $s3 512 108 412 118 $C_WHITE $C_BORDER $true | Out-Null
    Add-Rect $s3 512 108 8 118 $C_TOMATO -1 $false | Out-Null
    Add-Text $s3 534 118 378 24 "重大修复 ①：抢救丢失的番茄 fruit 器官" 13.5 $C_TOMATO $true | Out-Null
    Add-Text $s3 534 146 378 72 "原玉米正则漏掉果实，还将 179 条 Fruit pericarp 错判成 seed/kernel！升级 tissue_v2 后：`r`n• fruit 样本数：0 → 549 条`r`n• other/unknown：677 → 47 条（多组织桥接研究 16 → 20 个）" 11 $C_NAVY | Out-Null

    Add-Rect $s3 512 243 412 118 $C_WHITE $C_BORDER $true | Out-Null
    Add-Rect $s3 512 243 8 118 $C_DARK_GREEN -1 $false | Out-Null
    Add-Text $s3 534 253 378 24 "重大修复 ②：53 个原始品种标签 100% 规范化" 13.5 $C_DARK_GREEN $true | Out-Null
    Add-Text $s3 534 281 378 72 "合并拼写/简称变体（MM/monomaker/MoneyMarker → Moneymaker，cv. Alisa Craig → Ailsa Craig），剔除 root、FORL 抗性表型组等非品种元数据错误（未映射强标签 = 0）。" 11 $C_NAVY | Out-Null

    Add-Rect $s3 512 378 412 118 $C_WHITE $C_BORDER $true | Out-Null
    Add-Rect $s3 512 378 8 118 $C_AMBER -1 $false | Out-Null
    Add-Text $s3 534 388 378 24 "重大发现 ③：隔离 145+ 突变体 → 构成 H2 代理集" 13 $C_AMBER $true | Out-Null
    Add-Text $s3 534 416 378 72 "大量样本 cultivar 写自然品种名，但 genotype 实为 dml2-3 / rin / RNAi 株系！隔离后既净化了 Task 4，又零成本获得 15 个同研究 WT vs 单基因突变配对研究用于先验 H2。" 11 $C_NAVY | Out-Null

    # =========================================================================
    # SLIDE 4: PHASE 1 ACHIEVEMENT 2 — T03 SANDBOX & PXN VERDICT
    # =========================================================================
    $s4 = New-CleanSlide 4
    Add-Header $s4 "03  第一阶段成果 ②" "T03 跨研究标准化沙箱与 PXN 实证裁决：传统跨批对齐在 LOSO 崩塌" 4

    # Left Card: Native Horizontal Bar Chart (LOSO Macro-F1 vs Inflated ~0.985)
    Add-Rect $s4 36 108 520 388 $C_WHITE $C_BORDER $true | Out-Null
    Add-Text $s4 52 120 488 26 "模拟番茄高共线队列 (V=0.817, 10% 协议偏移)：LOSO Macro-F1" 13 $C_DARK_GREEN $true | Out-Null
    Add-Text $s4 52 146 488 18 "注：同研究随机切分 (inflated) 所有方法均虚高至 0.98–0.99，毫无区分度" 10 $C_MUTED | Out-Null

    $bars = @(
        @("upc_approx (A组)", 0.794, $C_DARK_GREEN, "0.794  (n=1 严格不变)"),
        @("tsp_rank (A组)",   0.786, $C_DARK_GREEN, "0.786  (n=1 零值安全)"),
        @("qn_target (B组)",  0.781, $C_MID_GREEN,  "0.781  (log2下n=1可用)"),
        @("tdm (B组)",        0.781, $C_SLATE_BAR,  "0.781  (需整批, 不可n=1)"),
        @("yugene (A组)",     0.752, $C_MID_GREEN,  "0.752  (n=1 严格不变)"),
        @("raw_log2 (A组)",   0.722, $C_MID_GREEN,  "0.722  (裸数据基准)"),
        @("ruvg_seg (B组)",   0.538, $C_AMBER,      "0.538  (跌幅 -0.44)"),
        @("combat_addon (B)", 0.254, $C_TOMATO,     "0.254  (跌幅 -0.73 崩塌)"),
        @("fsqn (B组)",       0.248, $C_TOMATO,     "0.248  (跌幅 -0.74 崩塌)")
    )
    $y0 = 178
    $maxBarW = 205.0
    for ($i = 0; $i -lt $bars.Count; $i++) {
        $rowY = $y0 + ($i * 33)
        Add-Text $s4 46 $rowY 124 24 $bars[$i][0] 10 $C_NAVY ($i -lt 2 -or $i -ge 7) $ppAlignRight $msoAnchorMiddle | Out-Null
        # Background track
        Add-Rect $s4 176 ($rowY + 4) $maxBarW 16 (Rgb 238 242 240) -1 $false | Out-Null
        # Value bar
        $bw = [math]::Round($maxBarW * $bars[$i][1], 1)
        Add-Rect $s4 176 ($rowY + 4) $bw 16 $bars[$i][2] -1 $false | Out-Null
        # Value label cleanly aligned outside track
        Add-Text $s4 388 $rowY 160 24 $bars[$i][3] 9.5 $bars[$i][2] $true $ppAlignLeft $msoAnchorMiddle | Out-Null
    }

    # Right Side: 2 Verdict Cards
    Add-Rect $s4 574 108 350 184 $C_WHITE $C_BORDER $true | Out-Null
    Add-Rect $s4 574 108 350 6 $C_TOMATO -1 $false | Out-Null
    Add-Text $s4 590 122 320 26 "PXN (2026) 官方源码实测裁决" 14 $C_TOMATO $true | Out-Null
    Add-Text $s4 590 152 320 132 "• 核实官方 MIT R 包 (zhiningsui/PXN)，18.1 秒复现论文 Table 2 至 3 位小数 (0.1596 vs 0.1597)；`r`n• 关键隐患：在零配对输入下不报错、静默降级！打乱/不相交样本 MSE 劣化 1.95–2.20×；`r`n• 工程定性：列为 B 组负对照，绝不进主线。" 11 $C_NAVY | Out-Null

    Add-Rect $s4 574 308 350 188 $C_LIGHT_GRN $C_MID_GREEN $true | Out-Null
    Add-Text $s4 590 320 320 26 "真实 GEO 实证 + 神经网络诚实门禁 (91 pytest)" 13 $C_DARK_GREEN $true | Out-Null
    Add-Text $s4 590 352 320 136 "1. 真实番茄 GEO (T07a)：23 样本品种 LOSO 从 0.95–1.00 崩至 0.09–0.40；76 样本守卫折 combat_addon 崩至 0.00；`r`n2. 神经网络实测 (T10, 8 种子 + 445 条真实番茄 GO 通路 GMT)：PathwaySparseDANN 从 0.14 回血至 0.237，但小样本仍显著输给线性基线 (0.419–0.472, p=0.0078) → 不盲目堆深度网，待全量 3,206 样本再启。" 10.5 $C_NAVY | Out-Null

    # =========================================================================
    # SLIDE 5: DUAL-ANCHOR ARCHITECTURE
    # =========================================================================
    $s5 = New-CleanSlide 5
    Add-Header $s5 "04  核心架构" "PhytoAnchor 双锚定设计：序列解耦遗传身份，单样本表达解耦动态上下文" 5

    # 4 horizontal pillars with arrows
    $pillars = @(
        @("Task 1 · 技术与协议锚点", $C_MID_GREEN, "补齐 76% 缺失建库方式", "Salmon 复合索引纳入番茄叶绿体 (NC_007898.3) 与 rRNA，结合 fastp 碱基指纹自动判别 poly(A) vs 去 rRNA（Choi 2026 茄科原理）。"),
        @("Task 4 · 序列身份锚点", $C_DARK_GREEN, "RNA-SNP 跨研究锁死品种", "编码区 RNA-SNP 在 0.5–1M reads 即达 100% 跨研究认证；面向小众/无参物种设计三级降级（单参编码 SNP → 无参 k-mer → 表达兜底）。"),
        @("Task 2/3 · 表达上下文锚点", $C_AMBER, "严格 n=1 判组织与状态", "仅用零泄露单样本特征（Raw / YuGene / TSP / UPC）识别 5 大器官、发育期与胁迫扰动，免疫跨研究品种共线。"),
        @("H2 · 科学假说精准重塑", $C_TOMATO, "RNA 相对 DNA 的正交增量", "先用 15 个公共 WT vs 单基因突变配对研究零成本实证边界：验证固定遗传身份后，表达谱的动态上下文独立增益，再定湿实验。")
    )
    for ($i = 0; $i -lt 4; $i++) {
        $px = 36 + ($i * 228)
        Add-Rect $s5 $px 116 206 250 $C_WHITE $C_BORDER $true | Out-Null
        Add-Rect $s5 $px 116 206 38 $pillars[$i][1] -1 $false | Out-Null
        Add-Text $s5 ($px + 8) 123 190 26 $pillars[$i][0] 11.5 $C_WHITE $true $ppAlignCenter $msoAnchorMiddle | Out-Null
        Add-Text $s5 ($px + 12) 166 182 28 $pillars[$i][2] 12 $pillars[$i][1] $true | Out-Null
        Add-Text $s5 ($px + 12) 198 182 156 $pillars[$i][3] 10.5 $C_NAVY | Out-Null
        if ($i -lt 3) {
            $arr = $s5.Shapes.AddShape($msoShapeRightArrow, ($px + 209), 226, 16, 20)
            $arr.Fill.Solid(); $arr.Fill.ForeColor.RGB = $C_MUTED; $arr.Line.Visible = $msoFalse
        }
    }

    # Bottom banner: REAL EMPIRICAL PROOFS (T09b AUROC=0.940 + T07b 11.7x ablation)
    Add-Rect $s5 36 386 888 110 $C_LIGHT_GRN $C_MID_GREEN $true | Out-Null
    Add-Text $s5 56 394 848 24 "已落盘的两项真实番茄 FASTQ 硬实证（T07b & T09b 零湿实验首证）" 13 $C_DARK_GREEN $true | Out-Null
    Add-Text $s5 56 420 848 70 "• 真实跨研究 RNA-SNP 彻底跑通（T09b, 14 洁净番茄样本 / 7 研究 / 29,310 纯合位点）：跨 9 年 (2014-2023)、跨 HiSeq 50bp SE vs NovaSeq PE、跨根/叶/果，达成 AUROC = 0.9398, p = 1.19e-6（中位 IBS 0.0011 vs 0.0294，27.6× 分离！Ailsa Craig 4/4 与 M82 4/4 均 100%，并证实 Task 1 质控拦截 0.0028% 废库不可或缺）；`r`n• 真实 head 5M vs seqtk 5M 消融（T07b, 填补文献缺口 #3）：表面 Pearson 0.977，但 11.3% (>2,200 个) 转录本偏差 >2×，p95 = 3.55 log2（≈ 11.7×）！" 10.2 $C_NAVY | Out-Null

    # =========================================================================
    # SLIDE 6: TOMATO PILOT MANIFEST & AWS BUDGET QUOTE
    # =========================================================================
    $s6 = New-CleanSlide 6
    Add-Header $s6 "05  预算与体量" "番茄 272 样本 Pilot 精确核算：`$25（≈¥180）替代本地 21.3 天下载" 6

    # Top 3 cohort mini-cards
    $cohorts = @(
        @("Task 2 · 组织上下文清单", "107 样本 / 37 研究", "覆盖叶/果/根/茎/花 5 大器官，含全部 18 个洁净多组织桥接研究"),
        @("Task 4 · 品种双通道清单", "111 样本 / 25 研究", "MM / M82 / MT / AC + Heinz 1706，单研究封顶 4–6 样本，含叶/茎桥接"),
        @("H2 · 近等基因公共代理集", "86 样本 / 15 配对研究", "同研究同品种同组织 WT vs 单基因突变/过表达，零湿实验先验边界")
    )
    for ($i = 0; $i -lt 3; $i++) {
        $cx = 36 + ($i * 302)
        Add-Rect $s6 $cx 108 284 102 $C_WHITE $C_BORDER $true | Out-Null
        Add-Text $s6 ($cx + 14) 116 256 20 $cohorts[$i][0] 11 $C_MUTED $true | Out-Null
        Add-Text $s6 ($cx + 14) 138 256 28 $cohorts[$i][1] 17 $C_DARK_GREEN $true | Out-Null
        Add-Text $s6 ($cx + 14) 168 256 38 $cohorts[$i][2] 9.8 $C_NAVY | Out-Null
    }

    # Middle strip: exact resolved volume
    Add-Rect $s6 36 222 888 34 $C_DARK_GREEN -1 $true | Out-Null
    Add-Text $s6 48 228 864 22 "三表去重并集：284 唯一 GSM (71 研究)  →  实测解析 272/284 (95.8%) = 348 条 100% AWS 免费 SRR  |  压缩 SRA 538.1 GB  |  中位 22.5M reads" 11.5 $C_WHITE $true $ppAlignCenter $msoAnchorMiddle | Out-Null

    # Bottom Left: Local vs AWS Comparison
    Add-Rect $s6 36 270 432 226 $C_WHITE $C_BORDER $true | Out-Null
    Add-Text $s6 52 282 400 24 "为什么必须转向 AWS us-east-1 云端就近计算？" 13.5 $C_NAVY $true | Out-Null
    Add-Rect $s6 52 314 400 76 $C_LIGHT_TOM -1 $true | Out-Null
    Add-Text $s6 64 322 376 62 "本地 Windows 实测瓶颈（0.3 MB/s）：`r`n• 拉取 538.1 GB 压缩 SRA 需连续满载 510 小时（≈ 21.3 天）`r`n• 硬盘仅余 5 GB 无法做全文件随机抽稀，被迫 head 引入误差" 10.5 $C_NAVY | Out-Null
    Add-Rect $s6 52 402 400 82 $C_LIGHT_GRN -1 $true | Out-Null
    Add-Text $s6 64 410 376 68 "AWS us-east-1 就近计算（c6i.8xlarge, 32 vCPU）：`r`n• 直连同区 s3://sra-pub-run-odp，内网拉取 `$0.00/GB，提速 500–1000×`r`n• 单样本处理完即删原始文件，最终仅回传 < 2 GB 矩阵与 VCF" 10.5 $C_DARK_GREEN $true | Out-Null

    # Bottom Right: Cost Quote Table
    Add-Rect $s6 486 270 438 226 $C_WHITE $C_BORDER $true | Out-Null
    Add-Text $s6 502 282 406 24 "AWS us-east-1 精确费用报价单（实测核算）" 13.5 $C_TOMATO $true | Out-Null

    $ctShape = $s6.Shapes.AddTable(5, 3, 502, 314, 406, 168)
    $ct = $ctShape.Table
    $ch = @("运行阶段 / 方案", "预计耗时", "估算总费用")
    $cr = @(
        @("Stage 0 冒烟 (12 样本+消融)", "~15–25 分钟", "< `$1"),
        @("Stage 1 全量 272 GSM (Spot)", "3.2–7.0 小时", "`$2.51 – `$5.85"),
        @("Stage 1 全量 (On-Demand 兜底)", "3.2–7.0 小时", "≤ `$11.52"),
        @("建议申请总预算 (含 2× 缓冲)", "含玉米对照/复算", "`$25 (≈ ¥180)")
    )
    for ($c = 1; $c -le 3; $c++) {
        $cell = $ct.Cell(1, $c)
        $cell.Shape.Fill.Solid(); $cell.Shape.Fill.ForeColor.RGB = $C_DARK_GREEN
        $cell.Shape.TextFrame.TextRange.Text = $ch[$c-1]
        $cell.Shape.TextFrame.TextRange.Font.Name = $FONT
        $cell.Shape.TextFrame.TextRange.Font.Size = 10.5
        $cell.Shape.TextFrame.TextRange.Font.Bold = $msoTrue
        $cell.Shape.TextFrame.TextRange.Font.Color.RGB = $C_WHITE
    }
    for ($r = 0; $r -lt 4; $r++) {
        for ($c = 1; $c -le 3; $c++) {
            $cell = $ct.Cell($r+2, $c)
            $cell.Shape.Fill.Solid()
            $cell.Shape.Fill.ForeColor.RGB = if ($r -eq 3) { $C_LIGHT_TOM } elseif ($r % 2 -eq 0) { $C_WHITE } else { $C_LIGHT_GRN }
            $cell.Shape.TextFrame.TextRange.Text = $cr[$r][$c-1]
            $cell.Shape.TextFrame.TextRange.Font.Name = $FONT
            $cell.Shape.TextFrame.TextRange.Font.Size = if ($r -eq 3) { 11 } else { 10 }
            $cell.Shape.TextFrame.TextRange.Font.Bold = if ($r -eq 3 -or $c -eq 3) { $msoTrue } else { $msoFalse }
            $cell.Shape.TextFrame.TextRange.Font.Color.RGB = if ($r -eq 3) { $C_TOMATO } else { $C_NAVY }
        }
    }
    $ct.Columns.Item(1).Width = 196
    $ct.Columns.Item(2).Width = 98
    $ct.Columns.Item(3).Width = 112

    # =========================================================================
    # SLIDE 7: PHASE 2 ROADMAP & MULTI-AGENT WORK ALLOCATION
    # =========================================================================
    $s7 = New-CleanSlide 7
    Add-Header $s7 "06  第二阶段规划" "Phase 2 三波次推进路线图与双机多智能体协同分工" 7

    $waves = @(
        @("Wave 2A/2A+ · 实证预热 [已超额闭环]", "零 AWS 成本拿下核心首证", $C_MID_GREEN, $C_LIGHT_GRN,
          "• 已验真闭环 (91 pytest 全绿)：`r`n  T05 红队加固 + T06/T10 沙箱与真实 GO GMT + T07b 真实 11.7× 消融 + T09b 真实 RNA-SNP (AUROC 0.940) + Fig 1–4 出版图。`r`n• 自主中期深挖进行中 (T11–T13)：`r`n  Moneymaker 染色体渐渗定位、真实 H2 突变体代理、无参 k-mer 实测与论文主表/Fig 5。"),
        @("Wave 2B · AWS 云端实跑", "批款后 1 天内闭环 (`$3–6)", $C_TOMATO, $C_LIGHT_TOM,
          "• T07 Stage 0 冒烟 (< `$1)：`r`n  跑 12 样本验证新版逐 SRR 防爆盘流水线（峰值 < 6 GB）。`r`n• [Gate 1 硬验收门]：`r`n  ≥11/12 成功且叶绿体分离正常才放行全量！`r`n• T08 Stage 1 全量 (`$3–6)：`r`n  8 并发跑完 272 样本 → 同步 <2 GB 矩阵/gVCF 回本地 → 立即销毁 EC2。"),
        @("Wave 2C · 顶刊大队列定稿", "落盘后 2–4 天出最终主图", $C_DARK_GREEN, $C_LIGHT_GRN,
          "• T09 Task 1：272 样本叶绿体协议分类器 AUC，回填 76% 缺失建库。`r`n• T10 Task 2：真实 5 器官 37 研究 LOSO 基准。`r`n• T11 Task 4 高潮决胜：`r`n  272 样本表达谱 vs RNA-SNP + 全库 GEO 番茄混系筛查！`r`n• T12 H2 裁决 & Gate 2：`r`n  15 配对研究定 H2 边界 → 决定湿实验与投稿。")
    )
    for ($i = 0; $i -lt 3; $i++) {
        $wx = 36 + ($i * 302)
        Add-Rect $s7 $wx 108 284 318 $C_WHITE $C_BORDER $true | Out-Null
        Add-Rect $s7 $wx 108 284 54 $waves[$i][2] -1 $false | Out-Null
        Add-Text $s7 ($wx + 12) 114 260 22 $waves[$i][0] 13.5 $C_WHITE $true | Out-Null
        Add-Text $s7 ($wx + 12) 137 260 20 $waves[$i][1] 10 (Rgb 235 245 240) $false | Out-Null
        Add-Text $s7 ($wx + 12) 172 260 246 $waves[$i][4] 10.5 $C_NAVY | Out-Null
    }

    # Bottom governance bar
    Add-Rect $s7 36 440 888 56 $C_LIGHT_AMB $C_AMBER $true | Out-Null
    Add-Text $s7 54 448 852 42 "双机多智能体闭环已跑通（GitHub 黑板 + Tailscale）：笔记本总控派单验真 + 台式机 16 核执行算法与测试（T03 Part A & B 均已零冲突回收验收），确保全流程可追溯、零幻觉、零成本泄漏。" 11 $C_NAVY $true $ppAlignLeft $msoAnchorMiddle | Out-Null

    # =========================================================================
    # SLIDE 8: DECISION ASK & EXPECTED DELIVERABLES
    # =========================================================================
    $s8 = New-CleanSlide 8
    Add-Header $s8 "07  总结与拍板" "本次汇报请求确认的 3 项决策与两周内预期硬交付" 8

    # 3 Decision Cards
    $asks = @(
        @("1", "批准 `$25（≈ ¥180）AWS us-east-1 试算预算", $C_TOMATO,
          "设置 `$20 告警 / `$30 预算阀；先花 < `$1 跑 12 样本冒烟过 Gate 1，再花 `$3–`$6 跑完 272 样本全量，同步 < 2 GB 结果后立刻销毁实例。"),
        @("2", "确认「番茄首发 + 暂缓湿实验」的止损节奏", $C_DARK_GREEN,
          "不盲目开湿实验；先用 272 样本真实公共数据 + 15 个天然 WT vs 单基因突变配对研究定清 H2 边界，再按需设计极精简湿实验验证。"),
        @("3", "两周内交付可支撑顶刊投稿的 4 项核心实证", $C_MID_GREEN,
          "① 真实番茄 Task 1–4 跨研究 LOSO 主图；② head vs seqtk 5M 实测消融（填补文献缺口 #3）；③ GEO 番茄公共库疑似品种混系筛查表；④ H2 边界与 Phase 3 规划。")
    )
    for ($i = 0; $i -lt 3; $i++) {
        $ay = 114 + ($i * 116)
        Add-Rect $s8 36 $ay 888 100 $C_WHITE $C_BORDER $true | Out-Null
        $badge = Add-Rect $s8 54 ($ay + 22) 56 56 $asks[$i][2] -1 $true
        $badge.Adjustments.Item(1) = 0.25
        $badge.TextFrame.VerticalAnchor = $msoAnchorMiddle
        $badge.TextFrame.TextRange.Text = $asks[$i][0]
        $badge.TextFrame.TextRange.Font.Name = $FONT
        $badge.TextFrame.TextRange.Font.Size = 24
        $badge.TextFrame.TextRange.Font.Bold = $msoTrue
        $badge.TextFrame.TextRange.Font.Color.RGB = $C_WHITE
        $badge.TextFrame.TextRange.ParagraphFormat.Alignment = $ppAlignCenter
        Add-Text $s8 128 ($ay + 16) 776 28 $asks[$i][1] 16 $asks[$i][2] $true | Out-Null
        Add-Text $s8 128 ($ay + 48) 776 46 $asks[$i][3] 11.5 $C_NAVY | Out-Null
    }

    # Closing banner
    Add-Rect $s8 36 466 888 34 $C_DARK_GREEN -1 $true | Out-Null
    Add-Text $s8 48 471 864 24 "感谢审阅！完整审计报告、脚本与报价明细见仓库：github.com/wzj22416059-ship-it/PhytoAnchor" 11.5 $C_WHITE $true $ppAlignCenter $msoAnchorMiddle | Out-Null

    # Save PPTX
    $outDir = Split-Path -Parent $OutPptx
    if (-not (Test-Path $outDir)) { New-Item -ItemType Directory -Path $outDir -Force | Out-Null }
    $pres.SaveAs($OutPptx)

    # Export slide PNG previews for visual QA
    if (-not (Test-Path $PreviewDir)) { New-Item -ItemType Directory -Path $PreviewDir -Force | Out-Null }
    for ($i = 1; $i -le $pres.Slides.Count; $i++) {
        $pngPath = Join-Path $PreviewDir ("slide_{0:D2}.png" -f $i)
        $pres.Slides.Item($i).Export($pngPath, "PNG", 1280, 720)
    }

    $slideCount = $pres.Slides.Count
    $pres.Close()
    Write-Output "SUCCESS: Saved $OutPptx ($slideCount slides) and PNG previews in $PreviewDir"
}
finally {
    $ppt.Quit()
    [System.Runtime.Interopservices.Marshal]::ReleaseComObject($ppt) | Out-Null
}
