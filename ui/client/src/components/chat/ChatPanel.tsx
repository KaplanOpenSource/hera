import { Send } from '@mui/icons-material';
import { Alert, Box, IconButton, Paper, Stack, TextField, Typography } from '@mui/material';
import { KeyboardEvent, useState } from 'react';
import { serverApi } from '../../api/api';
import { LlmSearchAnswer } from '../../api/ServerApi';
import { ChatPiecesTable } from './ChatPiecesTable';

export const SEARCH_FAILED_TEXT = 'The search failed. Check the server and the RAG in Settings.';
export const NO_PIECES_TEXT = 'No matching doc pieces were found.';

// The chat tab: the found doc pieces above, the prompt box at the bottom.
export const ChatPanel = () => {
  const [question, setQuestion] = useState('');
  const [answer, setAnswer] = useState<LlmSearchAnswer | null>(null);
  const [failed, setFailed] = useState(false);
  const [busy, setBusy] = useState(false);
  // Counts the answers, so each new one gets a fresh, open pieces table.
  const [answerCount, setAnswerCount] = useState(0);

  const ask = async () => {
    const asked = question.trim();
    if (!asked || busy) {
      return;
    }
    setBusy(true);
    const latest = await serverApi.llmSearch(asked);
    setBusy(false);
    setAnswer(latest);
    setAnswerCount((count) => count + 1);
    setFailed(latest === null);
  };

  // Enter asks; Shift+Enter starts a new line.
  const onKeyDown = (event: KeyboardEvent) => {
    if (event.key === 'Enter' && !event.shiftKey) {
      event.preventDefault();
      ask();
    }
  };

  const error = answer?.error;
  const chunks = answer?.chunks ?? [];

  return (
    <Paper sx={{ height: '100%', display: 'flex', flexDirection: 'column' }}>
      <Box sx={{ flex: 1, minHeight: 0, overflow: 'auto', p: 1 }}>
        {failed && <Alert severity="error">{SEARCH_FAILED_TEXT}</Alert>}
        {error && <Alert severity="warning">{error}</Alert>}
        {answer && !error && chunks.length === 0 && (
          <Typography variant="body2">{NO_PIECES_TEXT}</Typography>
        )}
        {chunks.length > 0 && <ChatPiecesTable key={answerCount} chunks={chunks} />}
      </Box>
      <Stack direction="row" spacing={1} alignItems="flex-end" sx={{ p: 1 }}>
        <TextField
          fullWidth
          multiline
          maxRows={6}
          size="small"
          placeholder="Ask about Hera"
          value={question}
          onChange={(event) => setQuestion(event.target.value)}
          onKeyDown={onKeyDown}
          disabled={busy}
        />
        <IconButton aria-label="Ask" onClick={ask} disabled={busy || !question.trim()}>
          <Send />
        </IconButton>
      </Stack>
    </Paper>
  );
};
