library(shiny)
library(stringr)
library(openxlsx)
library(sangerseqR)
library(DT)      # 新增：用于交互式美观表格
library(bslib)   # 新增：用于现代化UI主题

# 1. 定义现代化科研主题
app_theme <- bs_theme(
  version = 5,
  bootswatch = "minty", # 选用清爽直观的科研配色
  primary = "#18bc9c",
  base_font = font_google("Noto Sans SC")
)

ui <- fluidPage(
  theme = app_theme,
  
  # 顶部标题栏
  titlePanel(
    tags$div(
      style = "margin-bottom:20px; padding: 15px; background: #f8f9fa; border-radius: 8px; border-left: 5px solid #18bc9c;",
      tags$h2("seq split", style = "margin:0; font-weight:bold; color:#2c3e50;"),
      tags$small("基于 sangerseqR 的测序双峰分析工具", style = "color:#7f8c8d;")
    )
  ),
  
  sidebarLayout(
    # 左侧控制面板（卡片式）
    sidebarPanel(
      width = 3,
      class = "card p-3 shadow-sm",
      tags$h4(icon("sliders"), " 参数配置", class = "mb-3", style = "color:#2c3e50;"),
      
      fileInput(inputId = "ab1.input", label = "1. 上传测序文件 (.ab1)", accept = c(".ab1", ".AB1"), width = "100%"),
      
      textInput(inputId = "ratio.input", label = "2. 杂合峰检测阈值 (Ratio)", value = "0.2"),
      tags$small("提示: 第二峰与第一峰比值大于该阈值将被标记为真信号", style = "color:#95a5a6; display:block; margin-top:-10px; margin-bottom:15px;"),
      
      actionButton(inputId = "start", label = "开始运行分析", icon = icon("play"), class = "btn-primary w-100 mb-3"),
      
      hr(),
      tags$h4(icon("download"), " 结果导出", class = "mb-3", style = "color:#2c3e50;"),
      textInput(inputId = "filename", label = "保存的文件名", value = paste0("sangerseq_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".xlsx")),
      downloadButton(outputId = "res.download", label = "下载分析结果(xlsx) ", class = "btn-success w-100")
    ),
    
    # 右侧结果展示面板
    mainPanel(
      width = 9,
      tabsetPanel(
        id = "main_tabs",
        
        # 标签页 1：数据矩阵表格
        tabPanel(
          title = "数据矩阵浏览", icon = icon("table"),
          div(
            class = "card p-3 mt-3 shadow-sm",
            style = "border-top: 3px solid #18bc9c;",
            tags$h5(icon("list-ol"), " 峰值定量明细矩阵 (支持横向拖动与高级搜索)", class = "text-secondary mb-3"),
            # 使用 DTOutput 彻底解决无法拖动和显示不全的问题
            DTOutput(outputId = "table.output")
          )
        ),
        
        # 标签页 2：测序图可视化
        tabPanel(
          title = "测序色谱图", icon = icon("chart-line"),
          div(
            class = "card p-3 mt-3 shadow-sm",
            style = "border-top: 3px solid #3498db; overflow-x: auto;", # 支持图片横向滚动
            tags$h5(icon("image"), " 色谱信号图", class = "text-secondary mb-3"),
            plotOutput(outputId = "chromatogram.output", width = "3000px", height = "500px")
          )
        )
      )
    )
  ),
  
  # === 优雅的底部作者声明与 GitHub 链接 ===
  tags$footer(
    style = "text-align: center; padding: 20px 0; margin-top: 50px; border-top: 1px solid #e5e5e5; color: #7f8c8d; font-size: 14px;",
    tags$p(
      icon("code-branch"), " 开发与维护：", tags$strong("wenhaorobert"), 
      HTML("&nbsp;&nbsp;|&nbsp;&nbsp;"),
      icon("github"), " 代码开源：", 
      tags$a(href = "https://github.com/wenhaorobert/seq_split.git", "GitHub Repository", target = "_blank", style = "color: #18bc9c; text-decoration: none; font-weight:bold;")
    ),
    tags$p(style = "font-size: 12px; color: #bdc3c7;", "© 2026 wenhaorobert All Rights Reserved.")
  )
)

server <- function(input, output, session) {
  
  # 1. 响应式解析测序数据
  seq <- reactive({
    req(input$start)
    req(input$ab1.input)
    
    isolate({
      ratio_val <- as.numeric(input$ratio.input)
      if (is.na(ratio_val)) ratio_val <- 0.2
      
      res_seq <- readsangerseq(input$ab1.input$datapath)
      res_seq <- makeBaseCalls(res_seq, ratio = ratio_val)
      return(res_seq)
    })
  })
  
  # 2. 核心矩阵计算管道
  peakAmp <- reactive({
    req(seq())
    
    peakAmp_mat <- peakAmpMatrix(seq())
    df <- as.data.frame(peakAmp_mat)
    colnames(df) <- c("A", "C", "G", "T")
    
    ratio_cutoff <- as.numeric(input$ratio.input)
    if (is.na(ratio_cutoff)) ratio_cutoff <- 0.2
    
    df$ratio <- apply(df, 1, function(x) {
      a <- sort(x, decreasing = TRUE)
      if (a[1] == 0) return(0)
      a[2] / a[1]
    })
    
    df$sig <- ifelse(df$ratio > ratio_cutoff, TRUE, FALSE)
    
    # 获取碱基序列
    df$primaryseq <- t(str_split(primarySeq(seq(), string = TRUE), pattern = "", simplify = TRUE))
    df$secondaryseq <- t(str_split(secondarySeq(seq(), string = TRUE), pattern = "", simplify = TRUE))
    
    # 重新排列列顺序，让核心业务数据靠前显示
    df <- df[, c("primaryseq", "secondaryseq", "ratio", "sig", "A", "C", "G", "T")]
    return(df)
  })
  
  # 3. 使用 DT 渲染极其美观的交互式表格
  output$table.output <- renderDT({
    req(peakAmp())
    datatable(
      peakAmp(),
      rownames = TRUE,
      extensions = 'FixedColumns', # 锁定行号
      options = list(
        pageLength = 15,           # 每页显示15条
        scrollX = TRUE,            # 【核心】开启横向滚动条，彻底解决显示不全！
        scrollY = "500px",         # 纵向高度固定，带滚动条
        scrollCollapse = TRUE,
        dom = 'Bfrtip',
        style = "bootstrap5",
        language = list(
          search = "矩阵内搜索:",
          lengthMenu = "每页显示 _MENU_ 条记录",
          info = "显示第 _START_ 至 _END_ 项结果，共 _TOTAL_ 项",
          paginate = list(`next` = "下一页", previous = "上一页")
        )
      )
    ) %>% 
      # 额外美化：将 ratio 转换为百分比或保留3位小数，并且高亮真信号（sig == TRUE）
      formatRound(columns = 'ratio', digits = 3)
  })
  
  # 4. 渲染色谱图
  output$chromatogram.output <- renderPlot({
    req(seq())
    chromatogram(seq(), width = 200, height = 2, showcalls = "both")
  })
  
  # 5. 下载结果
  output$res.download <- downloadHandler(
    filename = function() { input$filename },
    content = function(file) {
      req(peakAmp())
      write.xlsx(peakAmp(), file = file)
    },
    contentType = "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"
  )
}

shinyApp(ui, server)