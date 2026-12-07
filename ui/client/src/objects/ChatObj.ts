import { LlmChatKind, LlmChatMessage, LlmChatPair } from '../api/ServerApi';
import { ChatAnswerStateEnum } from '../components/chat/ChatAnswerStateEnum';
import { RAG_ERROR_TEXT } from '../components/chat/chatTexts';
import { ChatTurn, ChatTurnTokens } from './ChatTurn';

const NO_TOKENS: ChatTurnTokens = {
  estimate: { prompt: null, pieces: null, project: null, history: null, answer: 0 },
  real: null,
};

// One LLM chat: its turns, oldest first; change methods return new turns and never change these.
export class ChatObj {
  constructor(
    public data: ChatTurn[],
  ) {
  }

  public get turns(): ChatTurn[] {
    return this.data;
  }

  public get lastTurn(): ChatTurn | null {
    if (this.data.length === 0) {
      return null;
    }
    return this.data[this.data.length - 1];
  }

  public get earlierTurns(): ChatTurn[] {
    return this.data.slice(0, -1);
  }

  public get busy(): boolean {
    return this.lastTurn !== null && this.lastTurn.answerState === ChatAnswerStateEnum.Running;
  }

  // The pairs to send with a new question; turns with no answer text (an error, or stopped at once) do not help the LLM.
  public historyToSend(): LlmChatPair[] {
    const history: LlmChatPair[] = [];
    for (const turn of this.data) {
      if (turn.answer) {
        history.push({ question: turn.question, answer: turn.answer });
      }
    }
    return history;
  }

  public withQuestion(question: string, sentPairs: number): ChatTurn[] {
    const turn: ChatTurn = {
      question,
      answer: '',
      tokens: NO_TOKENS,
      pieces: null,
      answerState: ChatAnswerStateEnum.Running,
      error: null,
      sentPairs,
      promptPairs: null,
    };
    return [...this.data, turn];
  }

  // Applies one stream message to the last turn; only while it is Running.
  public withMessage(message: LlmChatMessage): ChatTurn[] {
    return this.withRunningLast((last) => {
      if (message.kind === LlmChatKind.Pieces) {
        return { ...last, pieces: message.chunks ?? [] };
      }
      if (message.kind === LlmChatKind.PromptEstimate) {
        const estimate = {
          ...last.tokens.estimate,
          prompt: message.prompt_tokens ?? null,
          pieces: message.pieces_tokens ?? null,
          project: message.project_tokens ?? null,
          history: message.history_tokens ?? null,
        };
        const tokens = { ...last.tokens, estimate };
        return { ...last, tokens, promptPairs: message.history_pairs ?? null };
      }
      if (message.kind === LlmChatKind.Token) {
        const estimate = { ...last.tokens.estimate, answer: last.tokens.estimate.answer + 1 };
        const tokens = { ...last.tokens, estimate };
        return { ...last, answer: last.answer + (message.text ?? ''), tokens };
      }
      if (message.kind === LlmChatKind.Usage) {
        const real = { prompt: message.prompt_tokens ?? null, answer: message.answer_tokens ?? 0 };
        return { ...last, tokens: { ...last.tokens, real } };
      }
      if (message.kind === LlmChatKind.Done) {
        return { ...last, answerState: ChatAnswerStateEnum.Done };
      }
      if (message.kind === LlmChatKind.Error) {
        return { ...last, answerState: ChatAnswerStateEnum.Error, error: message.error || RAG_ERROR_TEXT };
      }
      return last;
    });
  }

  // A still Running last turn ended with no done or error message: Failed when the call failed, else Cut.
  public withStreamEnd(ok: boolean): ChatTurn[] {
    return this.withRunningLast((last) => {
      if (!ok) {
        return { ...last, answerState: ChatAnswerStateEnum.Failed };
      }
      return { ...last, answerState: ChatAnswerStateEnum.Cut };
    });
  }

  public withStopped(): ChatTurn[] {
    return this.withRunningLast((last) => {
      return { ...last, answerState: ChatAnswerStateEnum.Stopped };
    });
  }

  // The turns with the last one changed; the same turns when there is no Running last turn.
  private withRunningLast(change: (last: ChatTurn) => ChatTurn): ChatTurn[] {
    const last = this.lastTurn;
    if (last === null || last.answerState !== ChatAnswerStateEnum.Running) {
      return this.data;
    }
    return [...this.data.slice(0, -1), change(last)];
  }
}
