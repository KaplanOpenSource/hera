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

// The project part of the line, like ' (project 180)'; empty without a project.
export const projectText = (projectEstimate: number | null, about: string) => {
  if (projectEstimate === null) {
    return '';
  }
  return ` (project ${about}${projectEstimate})`;
};

// One short line: title, then prompt (project) + answer = total.
const lineText = (title: string, prompt: string, project: string, answer: number | null, total: number | null) => {
  return `${title}: ${prompt}${project} + ${numberText(answer)} = ${numberText(total)}`;
};

// The token numbers under the answer: one short line, swapped for the full table on hover.
export const ChatTokens = ({
  promptEstimate,
  projectEstimate,
  liveCount,
  ollamaCounts,
}: {
  promptEstimate: number | null,
  projectEstimate: number | null,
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
  const guessProject = projectText(projectEstimate, '');
  let line = lineText(GUESS_LINE_TITLE, numberText(promptEstimate), guessProject, liveCount, sum(promptEstimate, liveCount));
  if (ollamaCounts) {
    // Ollama gives no project count, so the real line still shows the guess, marked as such.
    const realProject = projectText(projectEstimate, 'about ');
    line = lineText(REAL_LINE_TITLE, realPromptText, realProject, realAnswer, sum(realPrompt, realAnswer));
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
          projectEstimate={projectEstimate}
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
