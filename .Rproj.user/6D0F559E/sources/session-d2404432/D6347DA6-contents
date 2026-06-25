

library(shiny)
library(stringr)
library(openxlsx)
library(sangerseqR)

ui <- fluidPage(
  headerPanel("Sangerseq"),
  mainPanel(fileInput(inputId = "ab1.input",label = "输入ab1文件",accept = ".ab1"),
            textInput(inputId = "ratio.input",label = "输入ratio",value = 0.2),
            actionButton(inputId = "start",label = "运行"),
            plotOutput(outputId = "chromatogram.output",width = "2000px"),
            tableOutput(outputId = "table.output"),
            textInput(inputId = "filename",label = "保存的文件名",value = paste("sangerseq",Sys.time(),".xlsx",sep = "")),
            downloadButton(outputId = "res.download",label = "下载结果"))
)

server <- function(input, output, session) {
  
  seq=reactive({
    input$start
    isolate({seq=readsangerseq(input$ab1.input$datapath);seq=makeBaseCalls(seq,ratio = input$ratio.input);return(seq)})
  })
  output$chromatogram.output=renderPlot({
    chromatogram(seq(), width = 200, height = 2, showcalls = "both")})
  peakAmp<-reactive({
    peakAmp<-peakAmpMatrix(seq())
    peakAmp<-as.data.frame(peakAmp)
    colnames(peakAmp)<-c("A","C","G","T")
    peakAmp$ratio<-apply(peakAmp,1,function(x){a=sort(x,decreasing = T);a[2]/a[1]})
    peakAmp$sig<-ifelse(peakAmp$ratio>input$ratio.input,T,F)
    peakAmp$primaryseq<-t(str_split(primarySeq(seq(),string = T),pattern = "",simplify = T))
    peakAmp$secondaryseq<-t(str_split(secondarySeq(seq(),string = T),pattern = "",simplify = T))
    return(peakAmp)
  })
  output$table.output<-renderTable({head(peakAmp())},rownames = T)
  output$res.download<-downloadHandler(
    filename = input$filename,
    content = function(file){
      write.xlsx(peakAmp(),file = file)
    },
    contentType = "xlsx"
  )
  
  
}

shinyApp(ui, server)