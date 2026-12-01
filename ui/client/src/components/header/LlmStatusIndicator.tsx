import { Typography } from '@mui/material';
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

const gigabytes = (bytes: number) => {
  return `${(bytes / 1e9).toFixed(1)} GB`;
};

// The download line, with sizes once Ollama reports them.
export const llmDownloadText = (answer: LlmStatusAnswer) => {
  if (!answer.total) {
    return `LLM ${answer.model}: downloading, size not known yet`;
  }
  return `LLM ${answer.model}: downloading ${llmPercent(answer)} (${gigabytes(answer.completed)} of ${gigabytes(answer.total)})`;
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
        <Typography variant="body2">
          {llmDownloadText(answer)}
        </Typography>
      )}
      {answer && view === LlmView.Ready && (
        <Typography variant="body2">{`LLM ${answer.model}: ready`}</Typography>
      )}
      {answer && view === LlmView.Failed && (
        <Typography variant="body2" sx={{ color: 'warning.main' }}>
          {`LLM ${answer.model}: download failed: ${answer.error}`}
        </Typography>
      )}
    </>
  );
};
