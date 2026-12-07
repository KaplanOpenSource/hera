import { Send, StopCircle } from '@mui/icons-material';
import { Button, FormControlLabel, IconButton, Stack, Switch, TextField, Typography } from '@mui/material';
import { KeyboardEvent, useState } from 'react';
import { ChatAnswerStateEnum } from './ChatAnswerStateEnum';
import { DELETE_CHAT_TEXT, NOT_SAVED_TEXT, SEND_PROJECT_TEXT } from './chatTexts';

// The bottom of a chat tab: the not saved warning, the project switch, Delete, the question box, and Ask or Stop.
export const ChatPromptBox = ({
  answerState,
  canSave,
  onAsk,
  onStop,
  onDelete,
}: {
  answerState: ChatAnswerStateEnum,
  canSave: boolean | null, // Null until the server said
  onAsk: (question: string, sendProject: boolean) => void,
  onStop: () => void,
  onDelete: () => void,
}) => {
  const [question, setQuestion] = useState('');
  // On: the open project's details go in the prompt.
  const [sendProject, setSendProject] = useState(true);
  const busy = answerState === ChatAnswerStateEnum.Running;

  const ask = () => {
    if (!question.trim() || busy) {
      return;
    }
    setQuestion('');
    onAsk(question, sendProject);
  };

  // Enter asks; Shift+Enter starts a new line.
  const onKeyDown = (event: KeyboardEvent) => {
    if (event.key === 'Enter' && !event.shiftKey) {
      event.preventDefault();
      ask();
    }
  };

  return (
    <>
      {canSave === false && (
        <Typography variant="caption" color="warning.main" sx={{ px: 1 }}>{NOT_SAVED_TEXT}</Typography>
      )}
      <Stack direction="row" alignItems="center" justifyContent="space-between" sx={{ px: 1 }}>
        <FormControlLabel
          control={<Switch size="small" checked={sendProject} onChange={(event) => setSendProject(event.target.checked)} />}
          label={<Typography variant="body2">{SEND_PROJECT_TEXT}</Typography>}
        />
        <Button size="small" onClick={onDelete} disabled={busy}>{DELETE_CHAT_TEXT}</Button>
      </Stack>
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
          <IconButton aria-label="Stop" onClick={onStop}>
            <StopCircle />
          </IconButton>
        )}
        {!busy && (
          <IconButton aria-label="Ask" onClick={ask} disabled={!question.trim()}>
            <Send />
          </IconButton>
        )}
      </Stack>
    </>
  );
};
