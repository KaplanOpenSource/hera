import { act, fireEvent, screen, within } from '@testing-library/react';
import { MemoryRouter } from 'react-router-dom';
import { expect, vi } from 'vitest';
import { ProjectLayout } from '../../src/components/layout/ProjectLayout';
import { ProjectObj } from '../../src/objects/ProjectObj';

type Mock = ReturnType<typeof vi.fn>;

export const LAYOUT_RECT = { x: 0, y: 0, width: 1200, height: 800, top: 0, left: 0, right: 1200, bottom: 800, toJSON: () => {} } as DOMRect;

// Gives flexlayout a size in jsdom, so it draws its tabs.
export const fakeLayoutSize = () => {
  vi.spyOn(Element.prototype, 'getBoundingClientRect').mockReturnValue(LAYOUT_RECT);
  globalThis.ResizeObserver = class {
    constructor(private callback: ResizeObserverCallback) {}
    observe(target: Element) {
      this.callback([{ target, contentRect: LAYOUT_RECT } as ResizeObserverEntry], this as unknown as ResizeObserver);
    }
    unobserve() {}
    disconnect() {}
  } as unknown as typeof ResizeObserver;
};

export const layoutOf = (projectName: string, chatSignal: number) => {
  return (
    <MemoryRouter>
      <ProjectLayout project={new ProjectObj({ name: projectName, documents: [] })} treeCollapsed={false} resetSignal={0} chatSignal={chatSignal} />
    </MemoryRouter>
  );
};

// The next chat call sends these messages, then ends.
export const streams = (postJsonLines: Mock, messages: object[]) => {
  postJsonLines.mockImplementationOnce(async (_path: string, _body: object, onMessage: (message: object) => void) => {
    for (const message of messages) {
      onMessage(message);
    }
    return true;
  });
};

// The next chat call stays open; the test sends each message and ends it.
export const openStream = (postJsonLines: Mock) => {
  const stream = { send: (_message: object) => { }, end: () => { } };
  postJsonLines.mockImplementationOnce((_path: string, _body: object, onMessage: (message: object) => void) => {
    stream.send = onMessage;
    return new Promise((resolve) => {
      stream.end = () => resolve(true);
    });
  });
  return stream;
};

// The chat panel of the selected chat tab; flexlayout keeps the others in the page, hidden.
export const shownChat = (): HTMLElement => {
  const shown: HTMLElement[] = [];
  for (const box of screen.queryAllByPlaceholderText('Ask about Hera')) {
    const content = box.closest('.flexlayout__tab') as HTMLElement;
    if (content.style.display !== 'none') {
      shown.push(content);
    }
  }
  expect(shown).toHaveLength(1);
  return shown[0];
};

// Types the question in the shown chat and presses Enter, then lets the answer render.
export const ask = async (question: string) => {
  const box = within(shownChat()).getByPlaceholderText('Ask about Hera');
  fireEvent.change(box, { target: { value: question } });
  await act(async () => {
    fireEvent.keyDown(box, { key: 'Enter' });
  });
};

// The tab strip buttons, which are all chat tabs here: the tree has no tab strip. Offscreen copies are skipped.
const chatTabButtons = (): Element[] => {
  const buttons: Element[] = [];
  for (const button of document.querySelectorAll('.flexlayout__tab_button')) {
    if (!button.className.includes('stamp')) {
      buttons.push(button);
    }
  }
  return buttons;
};

export const chatTabNames = (): string[] => {
  return chatTabButtons().map((button) => {
    return button.textContent ?? '';
  });
};

export const tabButton = (name: string): Element => {
  const found = chatTabButtons().filter((button) => {
    return button.textContent === name;
  });
  expect(found).toHaveLength(1);
  return found[0];
};

export const isSelected = (button: Element): boolean => {
  return button.className.includes('--selected');
};

// Answers the chat list and each saved chat by path; any other path gets null.
export const serveChats = (getJson: Mock, canSave: boolean, saved: { [chatId: string]: { title: string, turns: object[] } }) => {
  getJson.mockImplementation(async (path: string) => {
    if (path === '/llm/chats/P') {
      const chats = Object.entries(saved).map(([chatId, chat]) => {
        return { chatId, title: chat.title, turnCount: chat.turns.length };
      });
      return { canSave, chats };
    }
    for (const [chatId, chat] of Object.entries(saved)) {
      if (path === `/llm/chats/P/${chatId}`) {
        return { turns: chat.turns };
      }
    }
    return null;
  });
};
