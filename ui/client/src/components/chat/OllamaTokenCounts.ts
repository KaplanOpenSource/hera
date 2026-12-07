// The exact counts Ollama sends at the end. promptTokens is null when Ollama skipped it.
export type OllamaTokenCounts = {
  promptTokens: number | null,
  answerTokens: number,
};
