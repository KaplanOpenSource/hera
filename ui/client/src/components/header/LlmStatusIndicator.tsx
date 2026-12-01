import { SmartToy, WarningAmber } from '@mui/icons-material';
import { Box, Tooltip, Typography } from '@mui/material';
import { useEffect, useState } from 'react';
import { serverApi } from '../../api/api';
import { LlmStatusAnswer } from '../../api/ServerApi';

// How often to ask while the LLM downloads.
export const LLM_POLL_MS = 2000;

// What the top bar shows for the LLM.
export enum LlmView {
  Hidden = 'hidden',
  Downloading = 'downloading',
  Ready = 'ready',
  Failed = 'failed',
}

export const llmViewOf = (answer: LlmStatusAnswer | null) => {
  if (!answer || !answer.ollama) {
    return LlmView.Hidden;
  }
  if (answer.error) {
    return LlmView.Failed;
  }
  if (answer.ready) {
    return LlmView.Ready;
  }
  if (answer.downloading) {
    return LlmView.Downloading;
  }
  return LlmView.Hidden;
};

export const llmPercent = (answer: LlmStatusAnswer) => {
  if (!answer.total) {
    return '0.000%';
  }
  return `${(100 * answer.completed / answer.total).toFixed(3)}%`;
};

// Shows the LLM only when it applies: downloading, ready, or failed. Nothing without Ollama.
export const LlmStatusIndicator = () => {
  const [answer, setAnswer] = useState<LlmStatusAnswer | null>(null);

  useEffect(() => {
    let cancelled = false;
    let timer: ReturnType<typeof setTimeout> | undefined;
    const poll = async () => {
      const latest = await serverApi.llmStatus();
      if (cancelled) {
        return;
      }
      setAnswer(latest);
      if (llmViewOf(latest) === LlmView.Downloading) {
        timer = setTimeout(poll, LLM_POLL_MS);
      }
    };
    poll();
    return () => {
      cancelled = true;
      clearTimeout(timer);
    };
  }, []);

  const view = llmViewOf(answer);
  return (
    <>
      {answer && view === LlmView.Downloading && (
        <Tooltip title={`Downloading the LLM ${answer.model}`}>
          <Typography variant="caption" sx={{ cursor: 'default', whiteSpace: 'nowrap' }}>
            {`${answer.model} ${llmPercent(answer)}`}
          </Typography>
        </Tooltip>
      )}
      {answer && view === LlmView.Ready && (
        <Tooltip title={`LLM ready: ${answer.model}`}>
          <SmartToy fontSize="small" sx={{ cursor: 'default' }} />
        </Tooltip>
      )}
      {answer && view === LlmView.Failed && (
        <Tooltip title={`LLM ${answer.model}: ${answer.error}`}>
          <Box sx={{ cursor: 'default', display: 'flex', alignItems: 'center', gap: 0.5, color: 'warning.main' }}>
            <WarningAmber fontSize="small" />
            <Typography variant="caption" noWrap sx={{ maxWidth: 240 }}>
              {`LLM: ${answer.error}`}
            </Typography>
          </Box>
        </Tooltip>
      )}
    </>
  );
};
