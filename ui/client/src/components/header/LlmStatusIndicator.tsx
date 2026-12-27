import { Typography } from '@mui/material';
import { Fragment, useEffect, useState } from 'react';
import { serverApi } from '../../api/api';
import { LlmModelStatus, LlmStatusAnswer } from '../../api/ServerApi';

// How often to ask while the LLM downloads or the RAG is not up.
export const LLM_POLL_MS = 2000;

// What Settings shows for one model.
export enum LlmView {
  Hidden = 'hidden',
  Downloading = 'downloading',
  Ready = 'ready',
  Failed = 'failed',
}

export const llmViewOf = (model: LlmModelStatus) => {
  if (model.error) {
    return LlmView.Failed;
  }
  if (model.ready) {
    return LlmView.Ready;
  }
  if (model.downloading) {
    return LlmView.Downloading;
  }
  return LlmView.Hidden;
};

// The models to show: none without Ollama.
const shownModels = (answer: LlmStatusAnswer | null) => {
  if (!answer || !answer.ollama) {
    return [];
  }
  return answer.models;
};

const anyDownloading = (answer: LlmStatusAnswer | null) => {
  for (const model of shownModels(answer)) {
    if (llmViewOf(model) === LlmView.Downloading) {
      return true;
    }
  }
  return false;
};

// What Settings shows for the RAG.
export enum RagView {
  Hidden = 'hidden',
  NotUp = 'not-up',
  Ready = 'ready',
  ModelMissing = 'model-missing',
}

// Ollama may list "llama3" as "llama3:latest".
const sameModelName = (a: string, b: string) => {
  return a === b || a === `${b}:latest` || `${a}:latest` === b;
};

const modelReady = (answer: LlmStatusAnswer, name: string | null) => {
  if (!name) {
    return false;
  }
  for (const model of shownModels(answer)) {
    if (sameModelName(model.name, name) && model.ready) {
      return true;
    }
  }
  return false;
};

export const ragViewOf = (answer: LlmStatusAnswer | null) => {
  if (!answer || !answer.rag) {
    return RagView.Hidden;
  }
  if (!answer.rag.up) {
    return RagView.NotUp;
  }
  if (modelReady(answer, answer.rag.model)) {
    return RagView.Ready;
  }
  return RagView.ModelMissing;
};

export const llmPercent = (model: LlmModelStatus) => {
  if (!model.total) {
    return '0.000%';
  }
  return `${(100 * model.completed / model.total).toFixed(3)}%`;
};

const gigabytes = (bytes: number) => {
  return `${(bytes / 1e9).toFixed(1)} GB`;
};

// The download line, with sizes once Ollama reports them.
export const llmDownloadText = (model: LlmModelStatus) => {
  if (!model.total) {
    return `LLM: ${model.name}, downloading, size not known yet`;
  }
  return `LLM: ${model.name}, downloading ${llmPercent(model)} (${gigabytes(model.completed)} of ${gigabytes(model.total)})`;
};

// One line per model: downloading, ready, or failed. Nothing without Ollama. Then the RAG line.
export const LlmStatusIndicator = () => {
  const [answer, setAnswer] = useState<LlmStatusAnswer | null>(null);
  const ragView = ragViewOf(answer);

  useEffect(() => {
    let cancelled = false;
    let timer: ReturnType<typeof setTimeout> | undefined;
    const poll = async () => {
      const latest = await serverApi.llmStatus();
      if (cancelled) {
        return;
      }
      setAnswer(latest);
      if (anyDownloading(latest) || ragViewOf(latest) === RagView.NotUp) {
        timer = setTimeout(poll, LLM_POLL_MS);
      }
    };
    poll();
    return () => {
      cancelled = true;
      clearTimeout(timer);
    };
  }, []);

  return (
    <>
      {shownModels(answer).map((model) => {
        const view = llmViewOf(model);
        return (
          <Fragment key={model.name}>
            {view === LlmView.Downloading && (
              <Typography variant="body2">{llmDownloadText(model)}</Typography>
            )}
            {view === LlmView.Ready && (
              <Typography variant="body2">{`LLM: ${model.name}, ready`}</Typography>
            )}
            {view === LlmView.Failed && (
              <Typography variant="body2" sx={{ color: 'warning.main' }}>
                {`LLM: ${model.name}, download failed: ${model.error}`}
              </Typography>
            )}
          </Fragment>
        );
      })}
      {ragView === RagView.NotUp && (
        <Typography variant="body2">RAG: not running yet (it may still be building its index)</Typography>
      )}
      {ragView === RagView.Ready && (
        <Typography variant="body2">{`RAG: ready, uses ${answer?.rag?.model}`}</Typography>
      )}
      {ragView === RagView.ModelMissing && (
        <Typography variant="body2" sx={{ color: 'warning.main' }}>
          {`RAG: ready, but its model ${answer?.rag?.model} is not downloaded`}
        </Typography>
      )}
    </>
  );
};
