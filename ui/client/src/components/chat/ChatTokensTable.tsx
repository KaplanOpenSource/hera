import { Table, TableBody, TableCell, TableHead, TableRow } from '@mui/material';

export const TOKENS_TITLE = 'Token usage';
export const GUESS_HEADER = 'Guess (about)';
export const REAL_HEADER = 'Real (from Ollama)';
export const PROMPT_ROW = 'Prompt';
export const QUESTION_COLUMN = 'Question';
export const PIECES_COLUMN = 'Pieces';
export const PROJECT_COLUMN = 'Project';
export const HISTORY_COLUMN = 'Earlier chat';
export const ANSWER_ROW = 'Answer';
export const TOTAL_ROW = 'Total';
export const NO_TOKENS_TEXT = '-';
export const UNKNOWN_TOKENS_TEXT = 'unknown';

// Small, quiet cells: less padding, small grey text.
const CELL_SX = { py: 0.25, px: 1, typography: 'caption', color: 'text.secondary', borderColor: 'divider' };
// The prompt part cells: lighter, so they read as parts of Prompt.
const PART_SX = { ...CELL_SX, color: 'text.disabled' };

// A number as text, or '-' when it is not here yet.
export const numberText = (value: number | null) => {
  if (value === null) {
    return NO_TOKENS_TEXT;
  }
  return String(value);
};

// The sum of two numbers, or null when one is missing.
export const sum = (first: number | null, second: number | null) => {
  if (first === null || second === null) {
    return null;
  }
  return first + second;
};

// One row: its name, then the prompt, its four parts, answer and total texts.
const TokenRow = ({
  name,
  prompt,
  question,
  pieces,
  project,
  history,
  answer,
  total,
}: {
  name: string,
  prompt: string,
  question: string,
  pieces: string,
  project: string,
  history: string,
  answer: string,
  total: string,
}) => {
  return (
    <TableRow>
      <TableCell component="th" scope="row" sx={CELL_SX}>{name}</TableCell>
      <TableCell sx={CELL_SX}>{prompt}</TableCell>
      <TableCell sx={PART_SX}>{question}</TableCell>
      <TableCell sx={PART_SX}>{pieces}</TableCell>
      <TableCell sx={PART_SX}>{project}</TableCell>
      <TableCell sx={PART_SX}>{history}</TableCell>
      <TableCell sx={CELL_SX}>{answer}</TableCell>
      <TableCell sx={CELL_SX}>{total}</TableCell>
    </TableRow>
  );
};

// The full token table: the guesses and Ollama's exact counts, as prompt, its parts, answer and total.
export const ChatTokensTable = ({
  promptEstimate,
  questionEstimate,
  piecesEstimate,
  projectEstimate,
  historyEstimate,
  liveAnswer,
  realPrompt,
  realPromptText,
  realAnswer,
}: {
  promptEstimate: number | null,
  questionEstimate: number | null,
  piecesEstimate: number | null,
  projectEstimate: number | null,
  historyEstimate: number | null,
  liveAnswer: number,
  realPrompt: number | null,
  realPromptText: string,
  realAnswer: number | null,
}) => {
  return (
    <Table size="small" sx={{ width: 'auto' }}>
      <TableHead>
        <TableRow>
          <TableCell sx={{ ...CELL_SX, fontWeight: 'bold' }}>{TOKENS_TITLE}</TableCell>
          <TableCell sx={CELL_SX}>{PROMPT_ROW}</TableCell>
          <TableCell sx={PART_SX}>{QUESTION_COLUMN}</TableCell>
          <TableCell sx={PART_SX}>{PIECES_COLUMN}</TableCell>
          <TableCell sx={PART_SX}>{PROJECT_COLUMN}</TableCell>
          <TableCell sx={PART_SX}>{HISTORY_COLUMN}</TableCell>
          <TableCell sx={CELL_SX}>{ANSWER_ROW}</TableCell>
          <TableCell sx={CELL_SX}>{TOTAL_ROW}</TableCell>
        </TableRow>
      </TableHead>
      <TableBody>
        <TokenRow
          name={GUESS_HEADER}
          prompt={numberText(promptEstimate)}
          question={numberText(questionEstimate)}
          pieces={numberText(piecesEstimate)}
          project={numberText(projectEstimate)}
          history={numberText(historyEstimate)}
          answer={numberText(liveAnswer)}
          total={numberText(sum(promptEstimate, liveAnswer))}
        />
        <TokenRow
          name={REAL_HEADER}
          prompt={realPromptText}
          question={NO_TOKENS_TEXT}
          pieces={NO_TOKENS_TEXT}
          project={NO_TOKENS_TEXT}
          history={NO_TOKENS_TEXT}
          answer={numberText(realAnswer)}
          total={numberText(sum(realPrompt, realAnswer))}
        />
      </TableBody>
    </Table>
  );
};
