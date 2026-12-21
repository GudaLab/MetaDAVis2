# Requires: ellmer
# LLM-assisted interpretation of an analysis result table (opt-in, key-gated).
#
# result_df : a data.frame of results to interpret (e.g. a DA summary table)
# context   : short string describing what the table is (analysis name, groups)
# provider  : "anthropic","openai","ollama"
# model     : model id string
# api_key   : API key (optional; falls back to provider env var). Ignored for ollama.
# question  : the instruction/prompt

ai_interpretation_analysis <- function(
    result_df,
    context  = "microbiome differential abundance result",
    provider = "anthropic",
    model    = "claude-sonnet-4-6",
    api_key  = "",
    question = "Summarize the key findings for a non-statistician in 4-6 sentences, naming the most important taxa and the direction of change."
){
  if (!requireNamespace("ellmer", quietly = TRUE)) {
    stop("Package 'ellmer' is required. Install with install.packages('ellmer').")
  }
  if (is.null(result_df) || !is.data.frame(result_df) || nrow(result_df) == 0) {
    stop("No result table available to interpret. Run an analysis first, then select it here.")
  }

  # Trim to a compact, token-friendly preview
  preview <- utils::head(result_df, 40)
  table_txt <- paste(utils::capture.output(print(preview, row.names = FALSE)), collapse = "\n")

  key <- if (nzchar(api_key)) api_key else NULL

  chat <- switch(
    provider,
    anthropic = ellmer::chat_anthropic(model = model, api_key = key,
                                       system_prompt = "You are a careful microbiome data analyst. Be precise and avoid overstating significance."),
    openai    = ellmer::chat_openai(model = model, api_key = key,
                                    system_prompt = "You are a careful microbiome data analyst. Be precise and avoid overstating significance."),
    ollama    = ellmer::chat_ollama(model = model,
                                    system_prompt = "You are a careful microbiome data analyst. Be precise and avoid overstating significance."),
    stop("Unknown provider: ", provider)
  )

  prompt <- paste0(
    question, "\n\nContext: ", context,
    "\n\nResult table (first rows shown):\n", table_txt
  )

  answer <- tryCatch(
    chat$chat(prompt, echo = "none"),
    error = function(e) paste0("AI request failed: ", conditionMessage(e),
                               "\nCheck the API key, model name, and network access.")
  )

  list(
    text   = as.character(answer),
    prompt = prompt
  )
}
