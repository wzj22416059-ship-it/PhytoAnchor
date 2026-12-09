param(
    [string]$OutPptx = "D:\Gemini Workspace\phytoanchor\reports\PhytoAnchor_PI_Pitch_2026-12-08_v3_PI.pptx",
    [string]$PreviewDir = "C:\Users\HP\.gemini\antigravity\brain\02e71427-5d8e-41a5-a533-922f4307e50d\scratch\ppt_preview_v3_pi"
)

$ErrorActionPreference = "Stop"

function Rgb([int]$r, [int]$g, [int]$b) {
    return ($r + ($g * 256) + ($b * 65536))
}

# Palette: Botanical Emerald + Warm Tomato Accent + Clean Ivory
$C_DARK_GREEN = Rgb 20 69 47      # #14452F
$C_MID_GREEN  = Rgb 42 114 78     # #2A724E
$C_LIGHT_GRN  = Rgb 232 243 236   # #E8F3EC
$C_TOMATO     = Rgb 201 74 44     # #C94A2C
$C_TOMATO_BG  = Rgb 253 239 235   # #FDEFEB
$C_AMBER      = Rgb 209 122 10    # #D17A0A
$C_AMBER_BG   = Rgb 254 247 232   # #FEF7E8
$C_NAVY       = Rgb 26 43 60      # #1A2B3C
$C_MUTED      = Rgb 95 109 122    # #5F6D7A
$C_BG         = Rgb 247 249 248   # #F7F9F8
$C_WHITE      = Rgb 255 255 255
$C_BORDER     = Rgb 216 226 220   # #D8E2DC

$msoTrue = -1
$msoFalse = 0
$msoShapeRectangle = 1
$msoShapeRoundedRectangle = 5
$msoShapeRightArrow = 33
$msoTextOrientationHorizontal = 1
$ppLayoutBlank = 12
$ppAlignLeft = 1
$ppAlignCenter = 2
$ppAlignRight = 3
$msoAnchorTop = 1
$msoAnchorMiddle = 3

$FONT_MAIN = "Microsoft YaHei"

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

    function Add-Rect($slide, [float]$l, [float]$t, [float]$w, [float]$h, [int]$fillRgb, [int]$lineRgb = -1, [bool]$rounded = $false) {
        $shapeType = if ($rounded) { $msoShapeRoundedRectangle } else { $msoShapeRectangle }
        $sh = $slide.Shapes.AddShape($shapeType, $l, $t, $w, $h)
        if ($rounded) { $sh.Adjustments.Item(1) = 0.05 }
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

    function Add-Text($slide, [float]$l, [float]$t, [float]$w, [float]$h, [string]$text, [float]$size, [int]$rgb, [bool]$bold = $false, [int]$align = $ppAlignLeft, [int]$valign = $msoAnchorTop) {
        $tb = $slide.Shapes.AddTextbox($msoTextOrientationHorizontal, $l, $t, $w, $h)
        $tb.TextFrame.WordWrap = $msoTrue
        $tb.TextFrame.VerticalAnchor = $valign
        $tb.TextFrame.MarginLeft = 4
        $tb.TextFrame.MarginRight = 4
        $tb.TextFrame.MarginTop = 2
        $tb.TextFrame.MarginBottom = 2
        $tr = $tb.TextFrame.TextRange
        $tr.Text = $text
        $tr.Font.Name = $FONT_MAIN
        $tr.Font.NameFarEast = $FONT_MAIN
        $tr.Font.Size = $size
        $tr.Font.Bold = if ($bold) { $msoTrue } else { $msoFalse }
        $tr.Font.Color.RGB = $rgb
        $tr.ParagraphFormat.Alignment = $align
        return $tb
    }

    function Add-Header($slide, [string]$kicker, [string]$title, [int]$pageNum, [int]$totalPages = 8) {
        Add-Rect $slide 0 0 960 6 $C_DARK_GREEN | Out-Null
        $pill = Add-Rect $slide 36 18 170 22 $C_LIGHT_GRN -1 $true
        $pill.TextFrame.TextRange.Text = $kicker
        $pill.TextFrame.TextRange.Font.Name = $FONT_MAIN
        $pill.TextFrame.TextRange.Font.NameFarEast = $FONT_MAIN
        $pill.TextFrame.TextRange.Font.Size = 10
        $pill.TextFrame.TextRange.Font.Bold = $msoTrue
        $pill.TextFrame.TextRange.Font.Color.RGB = $C_DARK_GREEN
        $pill.TextFrame.TextRange.ParagraphFormat.Alignment = $ppAlignCenter

        Add-Text $slide 36 44 888 38 $title 23 $C_DARK_GREEN $true | Out-Null
        Add-Rect $slide 36 86 888 1.5 $C_BORDER | Out-Null
        Add-Text $slide 36 512 720 20 "PhytoAnchor  |  全球公共番茄转录组整合与质控项目进展汇报 (2026-12-08)" 9.5 $C_MUTED | Out-Null
        Add-Text $slide 840 512 84 20 "$pageNum / $totalPages" 10 $C_DARK_GREEN $true $ppAlignRight | Out-Null
    }

    # =========================================================================
    # SLIDE 1: TITLE & EXECUTIVE OVERVIEW (Plain Biology Language)
    # =========================================================================
    $s1 = New-CleanSlide 1 $C_DARK_GREEN
    Add-Rect $s1 0 0 18 540 $C_TOMATO | Out-Null
    Add-Rect $s1 60 56 260 28 $C_MID_GREEN -1 $true | Out-Null
    Add-Text $s1 66 60 248 22 "阶段进展汇报  ·  番茄公共转录组" 11 $C_WHITE $true $ppAlignCenter $msoAnchorMiddle | Out-Null

    Add-Text $s1 60 100 840 54 "PhytoAnchor" 42 $C_WHITE $true | Out-Null
    Add-Text $s1 60 156 840 42 "让全球公开的番茄转录组「看得清、拼得上、用得准」" 23 (Rgb 220 242 229) $true | Out-Null
    Add-Text $s1 60 204 820 44 "解决不同实验室数据拼不到一起、品种混杂、分析失真等难题；`r`n已用真实番茄公开数据跑通核心验证，现申请极小额云端算力完成标准库建设。" 13 (Rgb 196 221 208) | Out-Null

    $kpis = @(
        @("3,206 份", "洁净番茄公共样本", "剔除 55 份线虫/单细胞污染`r`n抢救 549 份果实标注"),
        @("29 倍优势", "品种识别抗干扰余量", "跨 9 年、跨器官稳认品种`r`n区分度 94% (中位 38×)"),
        @("2.1 秒", "同研究无参极速指纹", "单研究内仅 30 万条 100% 区分`r`n跨研究则由编码区 SNP 护航"),
        @("约 ¥180", "云端跑完 272 份标准库", "1 天完工 (替代本地 21 天)`r`n暂不花钱做湿实验")
    )
    for ($i = 0; $i -lt 4; $i++) {
        $kx = 60 + ($i * 212)
        Add-Rect $s1 $kx 276 196 154 (Rgb 29 88 61) (Rgb 66 136 101) $true | Out-Null
        $accentColor = if ($i -eq 3) { $C_TOMATO } else { (Rgb 124 222 170) }
        Add-Text $s1 ($kx + 14) 290 168 38 $kpis[$i][0] 24 $accentColor $true | Out-Null
        Add-Text $s1 ($kx + 14) 334 168 24 $kpis[$i][1] 11.5 $C_WHITE $true | Out-Null
        Add-Text $s1 ($kx + 14) 362 168 58 $kpis[$i][2] 10 (Rgb 196 221 208) | Out-Null
    }

    Add-Text $s1 60 474 840 28 "汇报重点：背景痛点  →  发现的问题  →  我们的做法与实证  →  比前人好多少  →  未来规划与预算申请" 11.5 (Rgb 185 215 198) | Out-Null

    # =========================================================================
    # SLIDE 2: BACKGROUND & WHY IT MATTERS
    # =========================================================================
    $s2 = New-CleanSlide 2
    Add-Header $s2 "01  研究背景" "全球公开了 3,200+ 份番茄转录组，为什么目前「看得见、用不了」？" 2

    # Left card: The Opportunity
    Add-Rect $s2 36 104 428 392 $C_WHITE $C_BORDER $true | Out-Null
    Add-Rect $s2 36 104 428 38 $C_DARK_GREEN -1 $false | Out-Null
    Add-Text $s2 52 112 396 24 "本来是一座免费的科研金矿" 14 $C_WHITE $true | Out-Null
    Add-Text $s2 52 156 396 320 "• 过去十多年，全球课题组在 NCBI 等公共库积累了超过 3,200 份番茄转录组（以及上万份玉米、水稻数据），覆盖叶、果、根、花、茎和各类逆境/突变体。`r`n`r`n• 如果能把这些数据可靠地整合起来，我们课题组可以：`r`n  1) 零湿实验成本挖掘品种特异基因、果实发育和抗逆规律；`r`n  2) 给自家新测的番茄样本做「背景体检」，一键核对品种有没有混、建库有没有问题；`r`n  3) 建立植物领域急需的跨实验室整合标准，产出高水平方法学论文。" 12 $C_NAVY | Out-Null

    # Right side: 3 Real-World Roadblocks
    $blocks = @(
        @("痛点一：公共数据本身「脏乱差」", $C_TOMATO, "标注五花八门：混着寄生线虫、单细胞测序，甚至上百份单基因突变体/转基因材料直接挂着野生型品种名，直接下载分析会把结论带偏。"),
        @("痛点二：实验室差异盖过真实生物学信号", $C_AMBER, "不同实验室用的测序仪、建库试剂盒、处理条件各不相同（76% 的研究甚至没写建库方式）。直接合在一起时，样本按「哪个实验室测的」聚堆，而不是按「品种或器官」聚堆。"),
        @("痛点三：现有「拉平」软件在植物中水土不服", $C_MID_GREEN, "过去动物/医学领域常用的批次校正软件，默认不同实验室测过相同的品种；但植物公共库里各家实验室各测各的品种，强行拉平会把真实的品种差异当噪音一起抹掉。")
    )
    for ($i = 0; $i -lt 3; $i++) {
        $by = 104 + ($i * 134)
        Add-Rect $s2 484 $by 440 122 $C_WHITE $C_BORDER $true | Out-Null
        Add-Rect $s2 484 $by 8 122 $blocks[$i][1] -1 $false | Out-Null
        Add-Text $s2 506 ($by + 12) 406 26 $blocks[$i][0] 13.5 $blocks[$i][1] $true | Out-Null
        Add-Text $s2 506 ($by + 42) 406 72 $blocks[$i][2] 11 $C_NAVY | Out-Null
    }

    # =========================================================================
    # SLIDE 3: FOUR CONCRETE PROBLEMS WE DISCOVERED
    # =========================================================================
    $s3 = New-CleanSlide 3
    Add-Header $s3 "02  我们发现了什么问题" "系统核查 3,261 份番茄与 71 篇文献后，揪出四个前人忽视的致命隐患" 3

    $probs = @(
        @("发现 1 · 公共库里藏着污染与「统计陷阱」", $C_TOMATO, "3,261 份番茄中揪出 55 份非常规样本（含 34 份根结线虫、21 份单细胞）；原分类漏掉 549 份果实；145+ 份突变体伪装成野生型。同时我们实测揪出「用待测样本自建位点面板会造成 20 倍虚假差异膨胀」（GSE65242 自建 0.41 vs 中性面板真实仅 0.0205），已固化防错闸门。"),
        @("发现 2 · 传统「强行拉平」软件一跨实验室就崩盘", $C_AMBER, "当不同实验室测的品种不重叠时，传统批次校正软件（如 ComBat、FSQN）在跨实验室测试中准确率从 98% 暴跌到 25% 甚至归零；2026 年最新发表的整合工具 PXN 在缺少配对样本时不报错，却悄悄把误差放大 2 倍以上。"),
        @("发现 3 · 偷懒「取前 500 万条序列」会造出上千假差异基因", $C_MID_GREEN, "过去很多大批量分析为省事直接截取测序文件开头 500 万条序列。我们在 6 份真实番茄原始数据上首次实测对比「截取开头」vs「均匀随机抽样」：表面相关性高达 0.98，实际上有 11.3%（超 2,200 个）基因表达量偏差超 2 倍，极端偏差达 11.7 倍！"),
        @("发现 4 · 单靠表达量认品种太脆弱，低深度测序也不够用", $C_DARK_GREEN, "即使在同一实验室、无批次干扰的干净番茄数据中，靠基因表达量区分不同品种的安全余量只有 1.32 倍，一跨实验室立刻被噪音淹没；同时我们实测推翻了「50-100 万条序列就够用」的旧看法（100 万条仅能检出 500 万条位点数的 24%），确立了 500 万条均匀抽样标准。")
    )
    for ($i = 0; $i -lt 4; $i++) {
        $col = $i % 2
        $row = [math]::Floor($i / 2)
        $cx = 36 + ($col * 452)
        $cy = 104 + ($row * 198)
        Add-Rect $s3 $cx $cy 436 184 $C_WHITE $C_BORDER $true | Out-Null
        Add-Rect $s3 $cx $cy 436 6 $probs[$i][1] -1 $false | Out-Null
        Add-Text $s3 ($cx + 18) ($cy + 16) 400 28 $probs[$i][0] 13.5 $probs[$i][1] $true | Out-Null
        Add-Text $s3 ($cx + 18) ($cy + 50) 400 124 $probs[$i][2] 11 $C_NAVY | Out-Null
    }

    # =========================================================================
    # SLIDE 4: HOW WE SOLVE IT (Plain-Language Dual-Anchor Strategy)
    # =========================================================================
    $s4 = New-CleanSlide 4
    Add-Header $s4 "03  我们的解法" "核心思路：把「是谁（遗传身份）」和「在干嘛（生理状态）」彻底分开算" 4

    $steps = @(
        @("第 1 步 · 自动体检与筛废", $C_MID_GREEN, "先把「坏样本」拦在门外", "利用番茄叶绿体与核糖体 RNA 比例自动判断建库方式（补齐 76% 缺失记录），自动拦截比对率极低或严重污染的「废库」，防止一颗老鼠屎坏一锅汤。"),
        @("第 2 步 · 序列「遗传身份证」", $C_DARK_GREEN, "直接从 RNA 读出品种指纹", "不靠容易波动的基因表达量，而是直接从表达的 RNA 序列里提取编码区纯合变异位点来认品种——无论采的是根、叶还是果，跨 9 年、跨测序仪都能认出同一个品种。"),
        @("第 3 步 · 单样本「独立尺子」", $C_AMBER, "看器官与处理绝不互相干扰", "彻底弃用需要把全库凑在一起「强行拉平」的旧软件；改用只看单个样本内部基因相对排序的独立标尺，新来 1 份样本就能直接分析，绝不被其他实验室带偏。"),
        @("第 4 步 · 无参兜底 + 公开先证", $C_TOMATO, "能推广到任意小众作物", "遇到没有高质量参考基因组的野生种或小众植物，自动切换「无参短序列指纹」；同时先用公开的野生型 vs 突变体数据摸清方法边界，先不急着花钱做湿实验。")
    )
    for ($i = 0; $i -lt 4; $i++) {
        $px = 36 + ($i * 228)
        Add-Rect $s4 $px 110 206 276 $C_WHITE $C_BORDER $true | Out-Null
        Add-Rect $s4 $px 110 206 38 $steps[$i][1] -1 $false | Out-Null
        Add-Text $s4 ($px + 8) 117 190 24 $steps[$i][0] 11.5 $C_WHITE $true $ppAlignCenter $msoAnchorMiddle | Out-Null
        Add-Text $s4 ($px + 12) 160 182 28 $steps[$i][2] 12 $steps[$i][1] $true | Out-Null
        Add-Text $s4 ($px + 12) 194 182 180 $steps[$i][3] 10.8 $C_NAVY | Out-Null
        if ($i -lt 3) {
            $arr = $s4.Shapes.AddShape($msoShapeRightArrow, ($px + 209), 232, 16, 20)
            $arr.Fill.Solid(); $arr.Fill.ForeColor.RGB = $C_MUTED; $arr.Line.Visible = $msoFalse
        }
    }

    Add-Rect $s4 36 406 888 86 $C_LIGHT_GRN $C_MID_GREEN $true | Out-Null
    Add-Text $s4 56 416 848 24 "一句话总结为什么这套方案更靠谱" 13 $C_DARK_GREEN $true | Out-Null
    Add-Text $s4 56 444 848 42 "过去大家总想用一个复杂的统计黑箱「既去掉实验室差异，又保留品种和器官差异」，结果顾此失彼；PhytoAnchor 回归生物学本质：静态遗传背景交给序列变异去锁死，动态器官与逆境状态交给单样本独立标尺去读取，互不打架。" 11 $C_NAVY | Out-Null

    # =========================================================================
    # SLIDE 5: REAL TOMATO PROOFS ALREADY ACHIEVED
    # =========================================================================
    $s5 = New-CleanSlide 5
    Add-Header $s5 "04  真实番茄实证结果" "已经用 20+ 份真实公开番茄原始数据跑出四项硬证据（零湿实验花费）" 5

    # Left panel: Visual comparison bars (Signal Margin & Cross-Study Proof)
    Add-Rect $s5 36 104 452 392 $C_WHITE $C_BORDER $true | Out-Null
    Add-Text $s5 54 118 416 26 "核心突破：序列身份证的抗干扰余量是表达谱的 29 倍" 13.5 $C_DARK_GREEN $true | Out-Null
    Add-Text $s5 54 146 416 36 "在同一实验室多品种番茄（GSE135232）中测得的「不同品种 vs 同一品种」差距倍数：" 10.5 $C_MUTED | Out-Null

    # Bar 1: RNA-SNP 186x
    Add-Text $s5 54 196 150 24 "我们的序列身份证" 11.5 $C_DARK_GREEN $true $ppAlignLeft $msoAnchorMiddle | Out-Null
    Add-Rect $s5 208 200 246 20 $C_DARK_GREEN -1 $false | Out-Null
    Add-Text $s5 216 200 230 20 "186 倍分离（抗跨实验室噪音余量极大）" 10 $C_WHITE $true $ppAlignLeft $msoAnchorMiddle | Out-Null

    # Bar 2: Expression 1.32x
    Add-Text $s5 54 236 150 24 "传统基因表达量" 11.5 $C_TOMATO $true $ppAlignLeft $msoAnchorMiddle | Out-Null
    Add-Rect $s5 208 240 246 20 (Rgb 238 242 240) -1 $false | Out-Null
    Add-Rect $s5 208 240 16 20 $C_TOMATO -1 $false | Out-Null
    Add-Text $s5 230 236 228 28 "仅 1.32 倍（一跨实验室立刻被噪音淹没）" 10 $C_TOMATO $true $ppAlignLeft $msoAnchorMiddle | Out-Null

    # Cross-study highlight box inside left card
    Add-Rect $s5 54 282 416 196 $C_LIGHT_GRN $C_MID_GREEN $true | Out-Null
    Add-Text $s5 70 294 384 24 "跨 7 个独立实验室真实盲测结果（14 份洁净番茄）" 12.5 $C_DARK_GREEN $true | Out-Null
    Add-Text $s5 70 324 384 142 "• 跨越 9 年（2014–2023）、跨越不同测序平台、跨越根/叶/果三种器官；`r`n• 同品种跨实验室中位差异仅 0.00077，异品种为 0.0293（中位拉开 38 倍！）；`r`n• 整体跨实验室区分度达 94%（双侧 p = 1.23e-6，12 份可评样本中 Ailsa Craig 4/4 与 M82 4/4 全部 100% 认准）；`r`n• 留一品种严格盲测（被测品种自身变异绝不入库）下，主力品种仍达 100%；`r`n• 同步验证「先拦废库」：2 份仅 0.003% 比对率的废库已在源头硬门槛拦截。" 10.2 $C_NAVY | Out-Null

    # Right panel: 3 Extra Biological & Practical Wins
    $wins = @(
        @("严苛防线：留一品种盲测 100% + 突变体背景质检", $C_TOMATO, "针对「位点面板是否自建过拟合」的严格审查，实测剔除被测品种自身变异后，Ailsa Craig 与 M82 跨实验室区分度依然保持 100%；同时在突变体队列中确认 GSE49289 零背景差异（0/1,231），检出 GSE65242 轻度背景分化（0.0205），并定位 Moneymaker 亚系 6/11 号染色体差异。"),
        @("明确技术边界：无参短序列适用「单研究内」极速区分", $C_MID_GREEN, "全程不输入参考基因组，单研究内仅需 30 万条序列、2.1 秒即可 100% 区分番茄品种（玉米 B73 vs Mo17 亦验证方向一致）；但跨研究实测易受建库差异干扰，因此精确定位为「单研究内无参工具」，跨实验室认证坚持用编码区序列身份证。"),
        @("科学克制：不盲目堆砌「深度学习/AI 噱头」", $C_AMBER, "我们专门搭建并实测了带番茄真实基因通路的深度神经网络，但在目前几百份小样本量下，复杂网络反而不如简洁稳健的统计方法可靠。我们选择尊重数据，先把基础标准库做扎实，等全量 3,200+ 样本到位后再评估。")
    )
    for ($i = 0; $i -lt 3; $i++) {
        $wy = 104 + ($i * 134)
        Add-Rect $s5 504 $wy 420 122 $C_WHITE $C_BORDER $true | Out-Null
        Add-Rect $s5 504 $wy 8 122 $wins[$i][1] -1 $false | Out-Null
        Add-Text $s5 524 ($wy + 10) 388 24 $wins[$i][0] 12.2 $wins[$i][1] $true | Out-Null
        Add-Text $s5 524 ($wy + 38) 388 78 $wins[$i][2] 10.2 $C_NAVY | Out-Null
    }

    # =========================================================================
    # SLIDE 6: HOW MUCH BETTER THAN PRIOR WORK (Clear Comparison Table)
    # =========================================================================
    $s6 = New-CleanSlide 6
    Add-Header $s6 "05  比前人好多少" "PhytoAnchor 相对传统转录组整合方案的六大可量化提升" 6

    $tblShape = $s6.Shapes.AddTable(7, 4, 36, 102, 888, 392)
    $tbl = $tblShape.Table
    $tbl.Columns.Item(1).Width = 148
    $tbl.Columns.Item(2).Width = 240
    $tbl.Columns.Item(3).Width = 260
    $tbl.Columns.Item(4).Width = 240

    $rows = @(
        @("比较维度", "前人 / 传统常规做法", "PhytoAnchor 新方案", "提升效果与核心价值"),
        @("跨实验室认品种", "依赖基因表达量（安全余量仅 1.32 倍，跨实验室准确率常暴跌至 9%–40%）", "提取 RNA 编码区序列指纹（余量 186 倍，跨 9 年中位拉开 38 倍，留一盲测 100%）", "抗干扰余量提升 29 倍，彻底免疫器官与实验室批次"),
        @("多库数据整合", "把所有样本凑一起「强行拉平」（跨库易崩至 0–25%，每加新样本须重算）", "单样本独立标尺（不依赖他人、来 1 份算 1 份，稳居 75%–79%）", "不误杀真实生物差异，新测样本即插即用"),
        @("样本质控「抓鬼」", "轻信数据库表面标注（混入线虫、假野生型、0.003% 低质量废库）", "自动建库反推 + 废库拦截 + 编码区遗传背景核验", "上线前自动揪出污染库与「假近等基因系」"),
        @("大批量抽样精度", "截取文件开头 500 万条图省事（11.3% 基因偏 >2×，极端达 11.7×）", "全文件均匀随机抽样 500 万条（且实测验证深度充分性）", "消除边缘假差异基因，填补领域实证空白"),
        @("物种推广范围", "强依赖高质量参考基因组，野生种和小众作物直接卡壳", "有参编码区指纹（跨实验室主线）+ 无参 30 万条/2.1 秒（同研究极速兜底）", "边界清晰，跨物种与单研究无参场景均已验证"),
        @("大规模处理效率", "实验室本地硬下载 272 份需连续 21 天，且单样本占盘 56 GB", "云端就近直连处理（单样本压至 <6 GB），3–7 小时全部跑完", "耗时缩短 70 倍以上，总算力成本仅约 ¥180")
    )

    for ($r = 0; $r -lt 7; $r++) {
        for ($c = 0; $c -lt 4; $c++) {
            $cell = $tbl.Cell($r + 1, $c + 1)
            $cell.Shape.TextFrame.TextRange.Text = $rows[$r][$c]
            $cell.Shape.TextFrame.TextRange.Font.Name = $FONT_MAIN
            $cell.Shape.TextFrame.TextRange.Font.NameFarEast = $FONT_MAIN
            $cell.Shape.TextFrame.VerticalAnchor = $msoAnchorMiddle
            $cell.Shape.Fill.Solid()
            if ($r -eq 0) {
                $cell.Shape.Fill.ForeColor.RGB = $C_DARK_GREEN
                $cell.Shape.TextFrame.TextRange.Font.Size = 11
                $cell.Shape.TextFrame.TextRange.Font.Bold = $msoTrue
                $cell.Shape.TextFrame.TextRange.Font.Color.RGB = $C_WHITE
            } else {
                $bgc = if ($r % 2 -eq 1) { $C_WHITE } else { $C_BG }
                if ($c -eq 3) { $bgc = $C_LIGHT_GRN }
                $cell.Shape.Fill.ForeColor.RGB = $bgc
                $cell.Shape.TextFrame.TextRange.Font.Size = 10
                $cell.Shape.TextFrame.TextRange.Font.Bold = if ($c -eq 0 -or $c -eq 3) { $msoTrue } else { $msoFalse }
                $cell.Shape.TextFrame.TextRange.Font.Color.RGB = if ($c -eq 3) { $C_DARK_GREEN } elseif ($c -eq 1) { $C_MUTED } else { $C_NAVY }
            }
        }
    }

    # =========================================================================
    # SLIDE 7: FUTURE ROADMAP (Short -> Mid -> Long Term)
    # =========================================================================
    $s7 = New-CleanSlide 7
    Add-Header $s7 "06  未来发展路线" "从「272 份番茄标准库」出发，走向高水平方法学论文与课题组自有工具" 7

    $phases = @(
        @("第一阶段 · 已完成", "摸清家底 + 小规模硬实证", $C_MID_GREEN, "零额外预算",
          "• 清洗 3,206 份番茄、6,789 份玉米、9,803 份水稻数据；`r`n• 核验 71 篇核心文献，锁定 5 大可发表的领域空白；`r`n• 在 20+ 份真实番茄原始数据上跑通序列身份证、无参兜底、抽样消融与突变体抓鬼。"),
        @("第二阶段 · 未来 2–3 周", "建成 272 份番茄标准基准库", $C_TOMATO, "仅需约 ¥180 云算力",
          "• 先花不到 ¥10 跑 12 份试跑验收，通过后 1 天内跑完 272 份精选番茄（覆盖 71 个研究、5 大器官、5 大品种、15 组突变体）；`r`n• 形成大规模、可复现的跨实验室终极证据链；`r`n• 同步完成全部论文主图与核心数据表。"),
        @("第三阶段 · 中长期发展", "顶刊论文 + 实验室工具沉淀", $C_DARK_GREEN, "先不急于花湿实验费",
          "• 论文产出：扩展至全库 3,206 份番茄并加入玉米/水稻验证普适性，冲刺 Genome Biology / PBJ / Molecular Plant 等方法学期刊；`r`n• 工具落地：沉淀为课题组日常「番茄样本质控与品种核验工具」，新测样本一键验真、一键对接全球公开数据；`r`n• 湿实验决策：待公共数据摸清边界后，再精准设计验证实验。")
    )
    for ($i = 0; $i -lt 3; $i++) {
        $rx = 36 + ($i * 302)
        Add-Rect $s7 $rx 108 284 320 $C_WHITE $C_BORDER $true | Out-Null
        Add-Rect $s7 $rx 108 284 44 $phases[$i][2] -1 $false | Out-Null
        Add-Text $s7 ($rx + 14) 114 256 18 $phases[$i][0] 10.5 (Rgb 228 242 234) $true | Out-Null
        Add-Text $s7 ($rx + 14) 131 256 20 $phases[$i][1] 13 $C_WHITE $true | Out-Null

        # Badge
        $bd = Add-Rect $s7 ($rx + 14) 164 166 24 $C_LIGHT_GRN -1 $true
        $bd.TextFrame.TextRange.Text = $phases[$i][3]
        $bd.TextFrame.TextRange.Font.Name = $FONT_MAIN
        $bd.TextFrame.TextRange.Font.NameFarEast = $FONT_MAIN
        $bd.TextFrame.TextRange.Font.Size = 10
        $bd.TextFrame.TextRange.Font.Bold = $msoTrue
        $bd.TextFrame.TextRange.Font.Color.RGB = $phases[$i][2]
        $bd.TextFrame.TextRange.ParagraphFormat.Alignment = $ppAlignCenter

        Add-Text $s7 ($rx + 14) 198 256 220 $phases[$i][4] 10.8 $C_NAVY | Out-Null

        if ($i -lt 2) {
            $arr = $s7.Shapes.AddShape($msoShapeRightArrow, ($rx + 286), 254, 14, 20)
            $arr.Fill.Solid(); $arr.Fill.ForeColor.RGB = $C_MUTED; $arr.Line.Visible = $msoFalse
        }
    }

    # Bottom value bar
    Add-Rect $s7 36 444 888 52 $C_AMBER_BG $C_AMBER $true | Out-Null
    Add-Text $s7 54 452 852 36 "风险控制策略：每一步都设「小步试跑门禁」——先花 <¥10 跑通 12 份样本确认无误再放量，整个过程透明可控，绝不盲目烧钱。" 11.5 $C_NAVY $true $ppAlignLeft $msoAnchorMiddle | Out-Null

    # =========================================================================
    # SLIDE 8: THREE CLEAR DECISIONS NEEDED FROM PI
    # =========================================================================
    $s8 = New-CleanSlide 8
    Add-Header $s8 "07  需要您拍板" "本次汇报恳请审批与确认的三项决策（总预算仅约 ¥180）" 8

    $asks = @(
        @("01", "审批约 ¥180（`$25）云端算力费，启动 272 份番茄标准库建设", $C_TOMATO, "实测全量跑完仅需 `$2.5–`$5.9（¥18–¥43），申请 `$25 含 2 倍复算与玉米对照缓冲。实行两步门禁：先花不到 ¥10 跑 12 份试跑，结果达标再放量。"),
        @("02", "确认「番茄为主战物种、暂缓湿实验」的务实推进策略", $C_DARK_GREEN, "优先服务本课题组最关注的番茄体系；先用全球公开数据把方法有效性和 15 组突变体对照边界彻底打穿，摸清规律后再决定是否需要花湿实验经费补测。"),
        @("03", "确认「方法学论文 + 实验室日常质控工具」双轨目标", $C_MID_GREEN, "一方面围绕 5 项已锁定的领域空白冲刺高水平方法学论文，另一方面把建库体检、品种验真与废库拦截沉淀为实验室常规测序后的标准质控流程。")
    )
    for ($i = 0; $i -lt 3; $i++) {
        $ay = 114 + ($i * 114)
        Add-Rect $s8 36 $ay 888 98 $C_WHITE $C_BORDER $true | Out-Null
        $badge = Add-Rect $s8 56 ($ay + 22) 54 54 $asks[$i][2] -1 $true
        $badge.TextFrame.TextRange.Text = $asks[$i][0]
        $badge.TextFrame.TextRange.Font.Name = $FONT_MAIN
        $badge.TextFrame.TextRange.Font.Size = 20
        $badge.TextFrame.TextRange.Font.Bold = $msoTrue
        $badge.TextFrame.TextRange.Font.Color.RGB = $C_WHITE
        $badge.TextFrame.TextRange.ParagraphFormat.Alignment = $ppAlignCenter
        Add-Text $s8 128 ($ay + 14) 776 28 $asks[$i][1] 15.5 $asks[$i][2] $true | Out-Null
        Add-Text $s8 128 ($ay + 46) 776 46 $asks[$i][3] 11.2 $C_NAVY | Out-Null
    }

    Add-Rect $s8 36 462 888 36 $C_DARK_GREEN -1 $true | Out-Null
    Add-Text $s8 48 468 864 24 "感谢审阅！完整技术细节、原始数据清单与预算明细均已归档，随时备查。" 11.5 $C_WHITE $true $ppAlignCenter $msoAnchorMiddle | Out-Null

    $outDir = Split-Path -Parent $OutPptx
    if (-not (Test-Path $outDir)) { New-Item -ItemType Directory -Path $outDir -Force | Out-Null }
    $pres.SaveAs($OutPptx)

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
