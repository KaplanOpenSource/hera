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

// The question + instructions guess: the prompt without the pieces, project and earlier chat; null until both guesses came.
export const questionGuess = (
  promptEstimate: number | null,
  piecesEstimate: number | null,
  projectEstimate: number | null,
  historyEstimate: number | null,
) => {
  if (promptEstimate === null || piecesEstimate === null) {
    return null;
  }
  let rest = promptEstimate - piecesEstimate;
  if (projectEstimate !== null) {
    rest -= projectEstimate;
  }
  if (historyEstimate !== null) {
    rest -= historyEstimate;
  }
  return rest;
};

// The prompt parts, like ' (121 + 200 + 800 + 50)'; a missing project or earlier chat part is left out.
export const partsText = (
  questionEstimate: number | null,
  piecesEstimate: number | null,
  projectEstimate: number | null,
  historyEstimate: number | null,
) => {
  if (questionEstimate === null) {
    return '';
  }
  const parts = [questionEstimate, piecesEstimate];
  if (projectEstimate !== null) {
    parts.push(projectEstimate);
  }
  if (historyEstimate !== null) {
    parts.push(historyEstimate);
  }
  return ` (${parts.join(' + ')})`;
};

// One short line: title, then prompt (parts) + answer = total.
const lineText = (title: string, prompt: string, parts: string, answer: number | null, total: number | null) => {
  return `${title}: ${prompt}${parts} + ${numberText(answer)} = ${numberText(total)}`;
};

// The token numbers under the answer: one short line, swapped for the full table on hover.
export const ChatTokens = ({
  promptEstimate,
  piecesEstimate,
  projectEstimate,
  historyEstimate,
  liveCount,
  ollamaCounts,
}: {
  promptEstimate: number | null,
  piecesEstimate: number | null,
  projectEstimate: number | null,
  historyEstimate: number | null,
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
  const questionEstimate = questionGuess(promptEstimate, piecesEstimate, projectEstimate, historyEstimate);
  const guessParts = partsText(questionEstimate, piecesEstimate, projectEstimate, historyEstimate);
  let line = lineText(GUESS_LINE_TITLE, numberText(promptEstimate), guessParts, liveCount, sum(promptEstimate, liveCount));
  if (ollamaCounts) {
    // Ollama does not split the prompt, so the real line has no parts.
    line = lineText(REAL_LINE_TITLE, realPromptText, '', realAnswer, sum(realPrompt, realAnswer));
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
          questionEstimate={questionEstimate}
          piecesEstimate={piecesEstimate}
          projectEstimate={projectEstimate}
          historyEstimate={historyEstimate}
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
