import { Send, StopCircle } from '@mui/icons-material';
import { Alert, Box, FormControlLabel, IconButton, LinearProgress, Paper, Stack, Switch, TextField, Typography } from '@mui/material';
import { KeyboardEvent, useRef, useState } from 'react';
import { serverApi } from '../../api/api';
import { LlmChatKind, LlmChatMessage, RagChunk } from '../../api/ServerApi';
import { NO_PROJECT, useProjectStore } from '../../stores/useProjectStore';
import { ChatPiecesTable } from './ChatPiecesTable';
import { ChatTokens, OllamaTokenCounts } from './ChatTokens';

export const SEARCH_FAILED_TEXT = 'The search failed. Check the server and the RAG in Settings.';
export const NO_PIECES_TEXT = 'No matching doc pieces were found.';
export const CUT_TEXT = 'The answer stopped early. Check the server and the RAG in Settings.';
export const STOPPED_TEXT = 'Stopped.';
export const RAG_ERROR_TEXT = 'The RAG sent an error.';
export const SEND_PROJECT_TEXT = 'Send project details';

// The chat tab: the found doc pieces, the answer growing word by word, the prompt box at the bottom.
export const ChatPanel = () => {
  const currProjectName = useProjectStore((state) => state.currProjectName);
  const [question, setQuestion] = useState('');
  // On: the open project's details go in the prompt.
  const [sendProject, setSendProject] = useState(true);
  // Null until the pieces message came.
  const [chunks, setChunks] = useState<RagChunk[] | null>(null);
  const [answerText, setAnswerText] = useState('');
  // The RAG's prompt size guess; null until it came.
  const [promptEstimate, setPromptEstimate] = useState<number | null>(null);
  // The RAG's guess for the doc pieces part; null until it came.
  const [piecesEstimate, setPiecesEstimate] = useState<number | null>(null);
  // The RAG's guess for the project part; null without a project.
  const [projectEstimate, setProjectEstimate] = useState<number | null>(null);
  // About one token per word message, so this live count is close, not exact.
  const [liveTokenCount, setLiveTokenCount] = useState(0);
  // Null until Ollama's usage message came.
  const [ollamaCounts, setOllamaCounts] = useState<OllamaTokenCounts | null>(null);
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
    setPromptEstimate(null);
    setPiecesEstimate(null);
    setProjectEstimate(null);
    setLiveTokenCount(0);
    setOllamaCounts(null);
    setError(null);
    setFailed(false);
    setCut(false);
    setStopped(false);
    setAnswerCount((count) => count + 1);
    let ended = false;
    const onMessage = (message: LlmChatMessage) => {
      if (message.kind === LlmChatKind.Pieces) {
        setChunks(message.chunks ?? []);
      } else if (message.kind === LlmChatKind.PromptEstimate) {
        setPromptEstimate(message.prompt_tokens ?? null);
        setPiecesEstimate(message.pieces_tokens ?? null);
        setProjectEstimate(message.project_tokens ?? null);
      } else if (message.kind === LlmChatKind.Token) {
        setAnswerText((text) => text + (message.text ?? ''));
        setLiveTokenCount((count) => count + 1);
      } else if (message.kind === LlmChatKind.Usage) {
        setOllamaCounts({ promptTokens: message.prompt_tokens ?? null, answerTokens: message.answer_tokens ?? 0 });
      } else if (message.kind === LlmChatKind.Done) {
        ended = true;
      } else if (message.kind === LlmChatKind.Error) {
        ended = true;
        setError(message.error || RAG_ERROR_TEXT);
      }
    };
    let projectName: string | undefined = undefined;
    if (sendProject && currProjectName && currProjectName !== NO_PROJECT) {
      projectName = currProjectName;
    }
    const ok = await serverApi.llmChat(asked, true, onMessage, controller.signal, projectName);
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
        {(promptEstimate !== null || liveTokenCount > 0 || ollamaCounts) && (
          <ChatTokens
            promptEstimate={promptEstimate}
            piecesEstimate={piecesEstimate}
            projectEstimate={projectEstimate}
            liveCount={liveTokenCount}
            ollamaCounts={ollamaCounts}
          />
        )}
        {cut && <Alert severity="warning">{CUT_TEXT}</Alert>}
        {stopped && <Typography variant="body2" color="text.secondary">{STOPPED_TEXT}</Typography>}
        {busy && <LinearProgress sx={{ mt: 1 }} />}
      </Box>
      <FormControlLabel
        sx={{ px: 1 }}
        control={<Switch size="small" checked={sendProject} onChange={(event) => setSendProject(event.target.checked)} />}
        label={<Typography variant="body2">{SEND_PROJECT_TEXT}</Typography>}
      />
      <Stack direction="row" spacing={1} alignItems="flex-end" sx={{ p: 1, pt: 0 }}>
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
