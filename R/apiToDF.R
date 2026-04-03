#' Transform DataCorral/FieldCollecotr JSON to data.frames
#' 
#' This function will take the JSON returned from DataCorral/LIMS databases and parse into usable data.frames
#' 
#' @param data a JSON content returned from LIMS
#' @param cols a character vector of column names
#' @param datatypes a character vector of data types for each column
#' 
#' @return A data.frame

apiToDF<- function(data, cols, datatypes){
  # Coerce the list of lists into an all character data.frame
  df<- data.frame(matrix(sapply(data, FUN = function(x){as.character(x)}), nrow = length(data), byrow = TRUE), stringsAsFactors = FALSE)
  # Apply the column names
  names(df)<- cols
  # Coerce the columns to the expected data type given DB Type
  for(i in 1:length(datatypes)){
    if(datatypes[i] %in% c("int", "bigint", "bit", "smallint", "tinyint")){
      df[, i]<- as.integer(df[, i])
    }
    if(datatypes[i] %in% c("float", "decimal", "money", "numeric", "real", "smallmoney")) {
      df[, i]<- as.numeric(df[, i])
    }
    if(datatypes[i] %in% c("datetime", "datatime2", "date")) {
      df[, i]<- as.POSIXct(df[, i], format = "%Y-%m-%dT%H:%M:%S")
    }
  }
  return(df)
}
