import { useState } from 'react';
import { Paper, Typography } from '@mui/material';
import { ChatTokensTable, NO_TOKENS_TEXT, TOKENS_TITLE, UNKNOWN_TOKENS_TEXT, numberText, sum } from './ChatTokensTable';

export const GUESS_LINE_TITLE = `${TOKENS_TITLE} (about)`;
export const REAL_LINE_TITLE = TOKENS_TITLE;

// The exact counts Ollama sends at the end. promptTokens is null when Ollama skipped it.
export type OllamaTokenCounts = {
  promptTokens: number | null,
  answerTokens: number,
};

// One short line: title, then prompt + answer = total.
const lineText = (title: string, prompt: string, answer: number | null, total: number | null) => {
  return `${title}: ${prompt} + ${numberText(answer)} = ${numberText(total)}`;
};

// The token numbers under the answer: one short line, swapped for the full table on hover.
export const ChatTokens = ({
  promptEstimate,
  liveCount,
  ollamaCounts,
}: {
  promptEstimate: number | null,
  liveCount: number,
  ollamaCounts: OllamaTokenCounts | null,
}) => {
  const [hovered, setHovered] = useState(false);
  let realPrompt: number | null = null;
  let realAnswer: number | null = null;
  let realPromptText = NO_TOKENS_TEXT;
  if (ollamaCounts) {
    realPrompt = ollamaCounts.promptTokens;
    realAnswer = ollamaCounts.answerTokens;
    realPromptText = UNKNOWN_TOKENS_TEXT;
    if (realPrompt !== null) {
      realPromptText = String(realPrompt);
    }
  }
  let line = lineText(GUESS_LINE_TITLE, numberText(promptEstimate), liveCount, sum(promptEstimate, liveCount));
  if (ollamaCounts) {
    line = lineText(REAL_LINE_TITLE, realPromptText, realAnswer, sum(realPrompt, realAnswer));
  }
  return (
    <Paper
      variant="outlined"
      sx={{ mt: 1, width: 'fit-content' }}
      onMouseEnter={() => setHovered(true)}
      onMouseLeave={() => setHovered(false)}
    >
      {hovered && (
        <ChatTokensTable
          promptEstimate={promptEstimate}
          liveAnswer={liveCount}
          realPrompt={realPrompt}
          realPromptText={realPromptText}
          realAnswer={realAnswer}
        />
      )}
      {!hovered && (
        <Typography variant="caption" color="text.secondary" sx={{ display: 'block', px: 1, py: 0.25 }}>{line}</Typography>
      )}
    </Paper>
  );
};
