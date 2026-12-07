import { Table, TableBody, TableCell, TableHead, TableRow } from '@mui/material';

export const TOKENS_TITLE = 'Token usage';
export const GUESS_HEADER = 'Guess (about)';
export const REAL_HEADER = 'Real (from Ollama)';
export const PROMPT_ROW = 'Prompt';
export const ANSWER_ROW = 'Answer';
export const TOTAL_ROW = 'Total';
export const NO_TOKENS_TEXT = '-';
export const UNKNOWN_TOKENS_TEXT = 'unknown';

// Small, quiet cells: less padding, small grey text.
const CELL_SX = { py: 0.25, px: 1, typography: 'caption', color: 'text.secondary', borderColor: 'divider' };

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

// One row: its name, then the prompt, answer and total texts.
const TokenRow = ({
  name,
  prompt,
  answer,
  total,
}: {
  name: string,
  prompt: string,
  answer: string,
  total: string,
}) => {
  return (
    <TableRow>
      <TableCell component="th" scope="row" sx={CELL_SX}>{name}</TableCell>
      <TableCell sx={CELL_SX}>{prompt}</TableCell>
      <TableCell sx={CELL_SX}>{answer}</TableCell>
      <TableCell sx={CELL_SX}>{total}</TableCell>
    </TableRow>
  );
};

// The full token table: the guesses and Ollama's exact counts, as prompt, answer and total.
export const ChatTokensTable = ({
  promptEstimate,
  liveAnswer,
  realPrompt,
  realPromptText,
  realAnswer,
}: {
  promptEstimate: number | null,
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
          <TableCell sx={CELL_SX}>{ANSWER_ROW}</TableCell>
          <TableCell sx={CELL_SX}>{TOTAL_ROW}</TableCell>
        </TableRow>
      </TableHead>
      <TableBody>
        <TokenRow
          name={GUESS_HEADER}
          prompt={numberText(promptEstimate)}
          answer={numberText(liveAnswer)}
          total={numberText(sum(promptEstimate, liveAnswer))}
        />
        <TokenRow
          name={REAL_HEADER}
          prompt={realPromptText}
          answer={numberText(realAnswer)}
          total={numberText(sum(realPrompt, realAnswer))}
        />
      </TableBody>
    </Table>
  );
};
