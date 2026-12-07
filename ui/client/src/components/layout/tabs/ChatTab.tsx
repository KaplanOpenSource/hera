import { IJsonTabNode } from 'flexlayout-react';
import { ReactNode } from 'react';
import { ChatPanel } from '../../chat/ChatPanel';
import { CHAT_ID_PREFIX } from '../../chat/makeChatId';
import { LayoutTab, TabRenderContext } from './LayoutTab';
import { TabKind } from './TabKind';

// The name of a chat tab before its first question.
export const CHAT_TAB_NAME = 'Chat';
const NAME_LENGTH = 30;

// One LLM chat. The tab id is the chat id, made once when the tab opens.
export class ChatTab extends LayoutTab {
  readonly kind = TabKind.Chat;

  get prefix(): string {
    return CHAT_ID_PREFIX;
  }

  // A chat id already starts with the prefix, so it is the tab id as is.
  id(chatId: string): string {
    return chatId;
  }

  // The start of the first question, cut short.
  tabName(question: string): string {
    const oneLine = question.replace(/\s+/g, ' ').trim();
    if (oneLine.length <= NAME_LENGTH) {
      return oneLine;
    }
    return `${oneLine.slice(0, NAME_LENGTH).trimEnd()}...`;
  }

  node(chatId: string): IJsonTabNode {
    return {
      ...this.baseNode(chatId),
      name: CHAT_TAB_NAME,
      config: { chatId },
    };
  }

  render({ config, onNewChat }: TabRenderContext): ReactNode {
    return <ChatPanel key={config?.chatId} chatId={config?.chatId} onNewChat={onNewChat} />;
  }
}

export const chatTab = new ChatTab();
