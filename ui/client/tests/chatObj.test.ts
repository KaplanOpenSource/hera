import { describe, it, expect } from 'vitest';
import { LlmChatKind, RagChunk } from '../src/api/ServerApi';
import { ChatAnswerStateEnum } from '../src/components/chat/ChatAnswerStateEnum';
import { RAG_ERROR_TEXT } from '../src/components/chat/chatTexts';
import { ChatObj } from '../src/objects/ChatObj';
import { ChatTurn } from '../src/objects/ChatTurn';

// A chat with one Running turn for the question.
const runningChat = (question = 'q', sentPairs = 0) => {
  return new ChatObj(new ChatObj([]).withQuestion(question, sentPairs));
};

// A turn that ended with this answer and state.
const endedTurn = (question: string, answer: string, answerState = ChatAnswerStateEnum.Done): ChatTurn => {
  const turn = runningChat(question).lastTurn!;
  return { ...turn, answer, answerState };
};

describe('ChatObj reading', () => {
  it('has no last turn and is not busy when empty', () => {
    const chat = new ChatObj([]);
    expect(chat.turns).toEqual([]);
    expect(chat.lastTurn).toBeNull();
    expect(chat.earlierTurns).toEqual([]);
    expect(chat.busy).toBe(false);
    expect(chat.historyToSend()).toEqual([]);
  });

  it('splits the last turn from the earlier ones', () => {
    const one = endedTurn('one', 'A');
    const two = endedTurn('two', 'B');
    const chat = new ChatObj([one, two]);
    expect(chat.turns).toEqual([one, two]);
    expect(chat.lastTurn).toBe(two);
    expect(chat.earlierTurns).toEqual([one]);
  });

  it('is busy only while the last turn is Running', () => {
    expect(runningChat().busy).toBe(true);
    expect(new ChatObj([endedTurn('one', 'A')]).busy).toBe(false);
  });

  it('sends only turns with answer text, oldest first', () => {
    const chat = new ChatObj([
      endedTurn('one', 'A'),
      endedTurn('two', '', ChatAnswerStateEnum.Error),
      endedTurn('three', 'C', ChatAnswerStateEnum.Stopped),
    ]);
    expect(chat.historyToSend()).toEqual([{ question: 'one', answer: 'A' }, { question: 'three', answer: 'C' }]);
  });
});

describe('ChatObj changes', () => {
  it('withQuestion adds a new Running turn and keeps the old data', () => {
    const turns = [endedTurn('one', 'A')];
    const changed = new ChatObj(turns).withQuestion('two', 1);
    expect(turns).toHaveLength(1);
    expect(changed).toHaveLength(2);
    expect(changed[1]).toMatchObject({
      question: 'two',
      answer: '',
      pieces: null,
      answerState: ChatAnswerStateEnum.Running,
      error: null,
      sentPairs: 1,
      promptPairs: null,
    });
    expect(changed[1].tokens.liveCount).toBe(0);
  });

  it('withMessage sets the pieces', () => {
    const chunks: RagChunk[] = [{ source: 's', section: null, chunk_type: null, metadata: {}, score: 1, excerpt: 'e' }];
    expect(runningChat().withMessage({ kind: LlmChatKind.Pieces, chunks })[0].pieces).toBe(chunks);
    expect(runningChat().withMessage({ kind: LlmChatKind.Pieces })[0].pieces).toEqual([]);
  });

  it('withMessage sets the prompt estimate and the prompt pair count', () => {
    const turn = runningChat().withMessage({
      kind: LlmChatKind.PromptEstimate,
      prompt_tokens: 300,
      pieces_tokens: 100,
      project_tokens: null,
      history_tokens: 20,
      history_pairs: 1,
    })[0];
    expect(turn.tokens).toMatchObject({ promptEstimate: 300, piecesEstimate: 100, projectEstimate: null, historyEstimate: 20 });
    expect(turn.promptPairs).toBe(1);
  });

  it('withMessage adds each word and counts it', () => {
    const chat = runningChat();
    const once = new ChatObj(chat.withMessage({ kind: LlmChatKind.Token, text: 'A' }));
    const turn = once.withMessage({ kind: LlmChatKind.Token, text: ' gas.' })[0];
    expect(turn.answer).toBe('A gas.');
    expect(turn.tokens.liveCount).toBe(2);
    expect(chat.lastTurn!.answer).toBe('');
  });

  it('withMessage sets the Ollama counts', () => {
    const turn = runningChat().withMessage({ kind: LlmChatKind.Usage, prompt_tokens: null, answer_tokens: 7 })[0];
    expect(turn.tokens.ollamaCounts).toEqual({ promptTokens: null, answerTokens: 7 });
  });

  it('withMessage done sets Done', () => {
    expect(runningChat().withMessage({ kind: LlmChatKind.Done })[0].answerState).toBe(ChatAnswerStateEnum.Done);
  });

  it('withMessage error sets Error at once, with the text or a default', () => {
    const turn = runningChat().withMessage({ kind: LlmChatKind.Error, error: 'Not running.' })[0];
    expect(turn.answerState).toBe(ChatAnswerStateEnum.Error);
    expect(turn.error).toBe('Not running.');
    expect(runningChat().withMessage({ kind: LlmChatKind.Error })[0].error).toBe(RAG_ERROR_TEXT);
  });

  it('withMessage changes nothing when the last turn is not Running', () => {
    const turns = [endedTurn('one', 'A', ChatAnswerStateEnum.Stopped)];
    expect(new ChatObj(turns).withMessage({ kind: LlmChatKind.Token, text: 'late' })).toBe(turns);
    const empty: ChatTurn[] = [];
    expect(new ChatObj(empty).withMessage({ kind: LlmChatKind.Token, text: 'late' })).toBe(empty);
  });

  it('withStreamEnd makes a Running turn Failed when not ok, else Cut', () => {
    expect(runningChat().withStreamEnd(false)[0].answerState).toBe(ChatAnswerStateEnum.Failed);
    expect(runningChat().withStreamEnd(true)[0].answerState).toBe(ChatAnswerStateEnum.Cut);
  });

  it('withStreamEnd keeps a turn that already ended', () => {
    const turns = [endedTurn('one', 'A', ChatAnswerStateEnum.Error)];
    expect(new ChatObj(turns).withStreamEnd(false)).toBe(turns);
  });

  it('withStopped makes a Running turn Stopped and keeps an ended one', () => {
    expect(runningChat().withStopped()[0].answerState).toBe(ChatAnswerStateEnum.Stopped);
    const turns = [endedTurn('one', 'A')];
    expect(new ChatObj(turns).withStopped()).toBe(turns);
  });

  it('changes only the last turn', () => {
    const one = endedTurn('one', 'A');
    const chat = new ChatObj(new ChatObj([one]).withQuestion('two', 1));
    const changed = chat.withMessage({ kind: LlmChatKind.Token, text: 'B' });
    expect(changed[0]).toBe(one);
    expect(changed[1].answer).toBe('B');
  });
});
