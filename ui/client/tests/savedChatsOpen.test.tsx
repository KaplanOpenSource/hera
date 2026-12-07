import { act, cleanup, fireEvent, render, screen, within } from '@testing-library/react';
import { afterEach, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { chatTabNames, fakeLayoutSize, isSelected, layoutOf, serveChats, shownChat, tabButton } from './helpers/chatLayout';
import { mockApiCall } from './helpers/mockApiCall';

// The left panel shows only the Chats part here.
vi.mock('../src/components/project/ProjectTreeView', async () => {
  const { SavedChatsList } = await import('../src/components/project/SavedChatsList');
  return {
    ProjectTreeView: ({
      onSelectItem,
    }: {
      onSelectItem: (rawId: string | undefined) => void,
    }) => {
      return <SavedChatsList onSelectItem={onSelectItem} />;
    },
  };
});

const { CHATS_TITLE, NO_CHATS_TEXT } = await import('../src/components/project/SavedChatsList');
const { useChatStore } = await import('../src/stores/useChatStore');

const ONE = 'chat-2026-12-07T10-15-00-123-A5H9';
const TWO = 'chat-2026-12-07T11-00-00-000-ZZ11';

const turn = (question: string, answer: string) => {
  return {
    question,
    answer,
    tokens: { estimate: { prompt: 10, pieces: 5, project: null, history: null, answer: 2 }, real: null },
    pieces: [],
    answerState: 'done',
    error: null,
    sentPairs: 0,
    promptPairs: 0,
  };
};

let getJson: ReturnType<typeof vi.fn>;
let deleteJson: ReturnType<typeof vi.fn>;

beforeAll(() => {
  fakeLayoutSize();
});

beforeEach(() => {
  vi.clearAllMocks();
  ({ getJson, deleteJson } = mockApiCall());
  serveChats(getJson, true, {
    [ONE]: { title: 'what is an agent?', turns: [turn('what is an agent?', 'A gas.')] },
    [TWO]: { title: 'how to run?', turns: [turn('how to run?', 'Press Run.')] },
  });
});

afterEach(() => {
  cleanup();
  useChatStore.getState().clearChats('');
});

const openProject = async () => {
  render(layoutOf('P', 0));
  await act(async () => {});
};

const listItem = (title: string): HTMLElement => {
  return within(screen.getByRole('list', { name: CHATS_TITLE })).getByText(title).closest('li') as HTMLElement;
};

const clickDelete = async (title: string, answer: string) => {
  await act(async () => {
    fireEvent.click(within(listItem(title)).getByRole('button', { name: 'Delete chat' }));
  });
  await act(async () => {
    fireEvent.click(screen.getByRole('button', { name: answer }));
  });
};

const clickSaved = async (title: string) => {
  await act(async () => {
    fireEvent.click(within(screen.getByRole('list', { name: CHATS_TITLE })).getByText(title));
  });
};

describe('the Chats part of the left panel', () => {
  it('lists the saved chats by first question', async () => {
    await openProject();

    screen.getByText(CHATS_TITLE);
    screen.getByText('what is an agent?');
    screen.getByText('how to run?');
    expect(screen.queryByText(NO_CHATS_TEXT)).toBeNull();
  });

  it('a click opens the saved chat in its own tab, with its turns', async () => {
    await openProject();

    await clickSaved('what is an agent?');

    expect(getJson).toHaveBeenCalledWith(`/llm/chats/P/${ONE}`, {}, expect.anything());
    expect(chatTabNames()).toEqual(['what is an agent?']);
    within(shownChat()).getByText('A gas.');
    expect(useChatStore.getState().chats[ONE].turns).toHaveLength(1);
  });

  it('a click on an open chat selects its tab and loads nothing', async () => {
    await openProject();
    await clickSaved('what is an agent?');
    await clickSaved('how to run?');
    expect(isSelected(tabButton('how to run?'))).toBe(true);
    const loads = getJson.mock.calls.length;

    await clickSaved('what is an agent?');

    expect(getJson.mock.calls.length).toBe(loads);
    expect(chatTabNames()).toEqual(['what is an agent?', 'how to run?']);
    expect(isSelected(tabButton('what is an agent?'))).toBe(true);
  });

  it('closing a saved chat tab keeps it in the list, and a click loads it again', async () => {
    await openProject();
    await clickSaved('what is an agent?');

    await act(async () => {
      fireEvent.click(tabButton('what is an agent?').querySelector('[title="Close"]')!);
    });
    expect(useChatStore.getState().chats[ONE]).toMatchObject({ title: 'what is an agent?', turns: null });
    await clickSaved('what is an agent?');

    within(shownChat()).getByText('A gas.');
    expect(getJson.mock.calls.filter((call) => call[0] === `/llm/chats/P/${ONE}`)).toHaveLength(2);
  });

  it('the new chat button opens a new tab that joins the list', async () => {
    await openProject();

    await act(async () => {
      fireEvent.click(screen.getByRole('button', { name: 'New chat' }));
    });

    expect(chatTabNames()).toEqual(['Chat']);
    listItem('Chat');
    expect(Object.keys(useChatStore.getState().chats)).toHaveLength(3);
  });

  it('delete asks, deletes the file and closes the tab', async () => {
    deleteJson.mockResolvedValue({ chatId: ONE });
    await openProject();
    await clickSaved('what is an agent?');

    await clickDelete('what is an agent?', 'Yes');

    expect(deleteJson.mock.calls[0][0]).toBe(`/llm/chats/P/${ONE}`);
    expect(chatTabNames()).toEqual([]);
    expect(Object.keys(useChatStore.getState().chats)).toEqual([TWO]);
  });

  it('No on the question keeps the chat', async () => {
    await openProject();
    await clickSaved('what is an agent?');

    await clickDelete('what is an agent?', 'No');

    expect(deleteJson).not.toHaveBeenCalled();
    expect(chatTabNames()).toEqual(['what is an agent?']);
  });

  it('deleting a chat never saved calls no server and closes its tab', async () => {
    await openProject();
    await act(async () => {
      fireEvent.click(screen.getByRole('button', { name: 'New chat' }));
    });

    await clickDelete('Chat', 'Yes');

    expect(deleteJson).not.toHaveBeenCalled();
    expect(chatTabNames()).toEqual([]);
    expect(Object.keys(useChatStore.getState().chats).sort()).toEqual([ONE, TWO]);
  });

  it('lists no chats when the project has none', async () => {
    serveChats(getJson, true, {});
    await openProject();

    screen.getByText(NO_CHATS_TEXT);
  });
});
