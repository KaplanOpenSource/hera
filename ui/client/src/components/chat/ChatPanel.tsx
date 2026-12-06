import { Send, StopCircle } from '@mui/icons-material';
import { Alert, Box, IconButton, LinearProgress, Paper, Stack, TextField, Typography } from '@mui/material';
import { KeyboardEvent, useRef, useState } from 'react';
import { serverApi } from '../../api/api';
import { LlmChatKind, LlmChatMessage, RagChunk } from '../../api/ServerApi';
import { ChatPiecesTable } from './ChatPiecesTable';

export const SEARCH_FAILED_TEXT = 'The search failed. Check the server and the RAG in Settings.';
export const NO_PIECES_TEXT = 'No matching doc pieces were found.';
export const CUT_TEXT = 'The answer stopped early. Check the server and the RAG in Settings.';
export const STOPPED_TEXT = 'Stopped.';
export const RAG_ERROR_TEXT = 'The RAG sent an error.';

// The chat tab: the found doc pieces, the answer growing word by word, the prompt box at the bottom.
export const ChatPanel = () => {
  const [question, setQuestion] = useState('');
  // Null until the pieces message came.
  const [chunks, setChunks] = useState<RagChunk[] | null>(null);
  const [answerText, setAnswerText] = useState('');
  const [error, setError] = useState<string | null>(null);
  const [failed, setFailed] = useState(false);
  const [cut, setCut] = useState(false);
  const [stopped, setStopped] = useState(false);
  const [busy, setBusy] = useState(false);
  // Counts the questions, so each new answer gets a fresh, folded pieces table.
  const [answerCount, setAnswerCount] = useState(0);
  const abortRef = useRef<AbortController | null>(null);

  const ask = async () => {
    const asked = question.trim();
    if (!asked || busy) {
      return;
    }
    const controller = new AbortController();
    abortRef.current = controller;
    setBusy(true);
    setChunks(null);
    setAnswerText('');
    setError(null);
    setFailed(false);
    setCut(false);
    setStopped(false);
    setAnswerCount((count) => count + 1);
    let ended = false;
    const onMessage = (message: LlmChatMessage) => {
      if (message.kind === LlmChatKind.Pieces) {
        setChunks(message.chunks ?? []);
      } else if (message.kind === LlmChatKind.Token) {
        setAnswerText((text) => text + (message.text ?? ''));
      } else if (message.kind === LlmChatKind.Done) {
        ended = true;
      } else if (message.kind === LlmChatKind.Error) {
        ended = true;
        setError(message.error || RAG_ERROR_TEXT);
      }
    };
    const ok = await serverApi.llmChat(asked, true, onMessage, controller.signal);
    abortRef.current = null;
    setBusy(false);
    setFailed(!ok);
    setCut(ok && !ended && !controller.signal.aborted);
  };

  const stop = () => {
    abortRef.current?.abort();
    setStopped(true);
  };

  // Enter asks; Shift+Enter starts a new line.
  const onKeyDown = (event: KeyboardEvent) => {
    if (event.key === 'Enter' && !event.shiftKey) {
      event.preventDefault();
      ask();
    }
  };

  return (
    <Paper sx={{ height: '100%', display: 'flex', flexDirection: 'column' }}>
      <Box sx={{ flex: 1, minHeight: 0, overflow: 'auto', p: 1 }}>
        {failed && <Alert severity="error">{SEARCH_FAILED_TEXT}</Alert>}
        {error && <Alert severity="warning">{error}</Alert>}
        {chunks && chunks.length === 0 && <Typography variant="body2">{NO_PIECES_TEXT}</Typography>}
        {chunks && chunks.length > 0 && <ChatPiecesTable key={answerCount} chunks={chunks} />}
        {answerText && (
          <Typography variant="body2" sx={{ whiteSpace: 'pre-wrap', mt: 1 }}>{answerText}</Typography>
        )}
        {cut && <Alert severity="warning">{CUT_TEXT}</Alert>}
        {stopped && <Typography variant="body2" color="text.secondary">{STOPPED_TEXT}</Typography>}
        {busy && <LinearProgress sx={{ mt: 1 }} />}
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
        {busy && (
          <IconButton aria-label="Stop" onClick={stop}>
            <StopCircle />
          </IconButton>
        )}
        {!busy && (
          <IconButton aria-label="Ask" onClick={ask} disabled={!question.trim()}>
            <Send />
          </IconButton>
        )}
      </Stack>
    </Paper>
  );
};
