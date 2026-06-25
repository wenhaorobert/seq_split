library(shiny)
library(stringr)
library(openxlsx)
library(sangerseqR)

ui <- fluidPage(
  headerPanel("Sangerseq"),
  mainPanel(
    fileInput(inputId = "ab1.input", label = "输入ab1文件", accept = c(".ab1", ".AB1")),
    textInput(inputId = "ratio.input", label = "输入ratio", value = "0.2"),
    actionButton(inputId = "start", label = "运行"),
    plotOutput(outputId = "chromatogram.output", width = "2000px"),
    tableOutput(outputId = "table.output"),
    textInput(inputId = "filename", label = "保存的文件名", value = paste0("sangerseq_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".xlsx")),
    downloadButton(outputId = "res.download", label = "下载结果")
  )
)

server <- function(input, output, session) {
  
  # 1. 解析测序文件（增加 req 拦截与数值转换）
  seq <- reactive({
    # 确保用户点击了按钮，且文件输入框不为空
    req(input$start)
    req(input$ab1.input)
    
    isolate({
      # 转换比值参数为数值型，防止字符串传入报错
      ratio_val <- as.numeric(input$ratio.input)
      if (is.na(ratio_val)) ratio_val <- 0.2 # 缺省安全值
      
      res_seq <- readsangerseq(input$ab1.input$datapath)
      res_seq <- makeBaseCalls(res_seq, ratio = ratio_val)
      return(res_seq)
    })
  })
  
  # 2. 渲染测序图（增加 req 确保数据存在再画图）
  output$chromatogram.output <- renderPlot({
    req(seq())
    chromatogram(seq(), width = 200, height = 2, showcalls = "both")
  })
  
  # 3. 核心矩阵计算 pipeline
  peakAmp <- reactive({
    req(seq())
    
    # 获取峰值矩阵并转为数据框
    peakAmp_mat <- peakAmpMatrix(seq())
    df <- as.data.frame(peakAmp_mat)
    colnames(df) <- c("A", "C", "G", "T")
    
    # 转换 ratio 阈值
    ratio_cutoff <- as.numeric(input$ratio.input)
    if (is.na(ratio_cutoff)) ratio_cutoff <- 0.2
    
    # 计算第二峰/第一峰的比值
    df$ratio <- apply(df, 1, function(x) {
      a <- sort(x, decreasing = TRUE)
      if (a[1] == 0) return(0) # 防止分母为 0
      a[2] / a[1]
    })
    
    df$sig <- ifelse(df$ratio > ratio_cutoff, TRUE, FALSE)
    
    # 提取主、次要序列
    df$primaryseq <- t(str_split(primarySeq(seq(), string = TRUE), pattern = "", simplify = TRUE))
    df$secondaryseq <- t(str_split(secondarySeq(seq(), string = TRUE), pattern = "", simplify = TRUE))
    
    return(df)
  })
  
  # 4. 渲染表格
  output$table.output <- renderTable({
    req(peakAmp())
    head(peakAmp())
  }, rownames = TRUE)
  
  # 5. 下载处理器
  output$res.download <- downloadHandler(
    filename = function() {
      input$filename
    },
    content = function(file) {
      req(peakAmp())
      write.xlsx(peakAmp(), file = file)
    },
    contentType = "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"
  )
}

shinyApp(ui, server)